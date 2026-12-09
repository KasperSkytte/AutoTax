import functools
import glob
import math
import os
import re

from snakemake.utils import validate

validate(config, schema="../schemas/config.schema.yaml")

TMP = config["tmp_dir"]
OUT = config["output_dir"]
LOGS = config["log_dir"]
BENCH = os.path.join(LOGS, "benchmarks")


def tmp(*f):
    return os.path.join(TMP, *f)


def out(*f):
    return os.path.join(OUT, *f)


def logpath(*name):
    return os.path.join(LOGS, f"{'_'.join(name)}.log")


def benchpath(*name):
    return os.path.join(BENCH, f"{'_'.join(name)}.tsv")


def script(name):
    return os.path.join(workflow.basedir, "scripts", name)


def new_flasvs(wildcards=None):
    "FLASVs generated from the input data, i.e. before merging with an existing FLASV database"
    return tmp("FLASVs_wclusters.fa") if config["cluster"] else tmp("FLASVs_longest.fa")


# same check as checkDBFiles() in autotax.bash, but before anything is run
_missing = [
    f
    for f in (config["silva_db"], config["silva_udb"], config["typestrains_udb"])
    if not (os.path.isfile(f) and os.path.getsize(f) > 0)
]
if _missing:
    raise WorkflowError(
        "The following database files were not found:\n"
        + "\n".join(_missing)
        + "\nYou can download and correctly reformat the SILVA database with the getsilvadb.sh script, "
        "refer to the documentation on https://github.com/KasperSkytte/autotax/ for instructions."
    )


# Bind the folders with the workflow scripts, input data, and databases into the container,
# so that it works regardless of where they are (apptainer only binds $HOME, cwd, and /tmp by default)
def bind_dirs():
    paths = [
        config["input"],
        config["flasvdb"],
        config["silva_db"],
        config["silva_udb"],
        config["typestrains_udb"],
    ]
    dirs = {workflow.basedir, os.path.realpath(workflow.basedir)}
    for p in filter(None, paths):
        dirs.update(
            {os.path.dirname(os.path.abspath(p)), os.path.dirname(os.path.realpath(p))}
        )
    return sorted(d for d in dirs if os.path.isdir(d) and d != "/")


_bind_args = " ".join(f"--bind {d}" for d in bind_dirs())
if _bind_args not in workflow.deployment_settings.apptainer_args:
    workflow.deployment_settings.apptainer_args = (
        f"{workflow.deployment_settings.apptainer_args} {_bind_args}".strip()
    )

# mergeTaxonomy uses a replacement file from the working directory if exactly one exists,
# add it as input so that changing it triggers a rerun
REPLACEMENT_FILES = [
    f for f in glob.glob("*") if "replacement" in f.lower() and os.path.isfile(f)
]


################################ resources ####################################
# Memory (mem_mb, MB) and runtime (minutes) of each rule are calculated by lambda functions
# in the resources directive of each rule from the size of the input and database files.
# The coefficients were obtained by benchmarking each rule on inputs of varying size
# (benchmarks of every run are written to {log_dir}/benchmarks/), and the values are
# multiplied by the attempt number, so that jobs failing due to too little memory or
# time are resubmitted with more when using --retries.
# Most important for memory are the reference databases, which are loaded into memory
# by usearch (UDB files) and SINA (ARB file), and threads for the R steps using forking.
# Runtime of the usearch -cluster_smallmem steps grows with the square of the input size.


def size_mb(*files):
    "Total size of the given files in MB"
    return sum(os.path.getsize(f) for f in files) / 1024**2


@functools.cache
def _abundant_uniques(path, mtime, minsize):
    n = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                size = re.search(r";size=(\d+)", line)
                if size is None or int(size.group(1)) < minsize:
                    break
                n += 1
    return n


def abundant_uniques(path):
    """
    Number of unique sequences with abundance >= denoise_minsize, which are the ones UNOISE3
    denoises (the rest are discarded). usearch -fastx_uniques sorts by decreasing abundance,
    so only the headers until the first sequence below denoise_minsize are read.
    """
    return _abundant_uniques(path, os.path.getmtime(path), config["denoise_minsize"])


def retry(value, attempt):
    "Scale a resource value by the attempt number (use --retries)"
    return int(math.ceil(value * attempt))


def usearch_global_jobs(threads):
    """
    Number of usearch_global processes running in parallel, each using usearch_global_jobsize
    threads and loading the database into memory.
    """
    return max(1, threads // config["usearch_global_jobsize"])


def usearch_global_splits(threads):
    """
    The input is split into splits + 1 files (one per parallel process, as in autotax.bash).
    At least 1, because "usearch -fastx_split -splits 0" fails (autotax.bash fails with 5-9
    threads, and with less than 5 threads it would split into one file per sequence). With a
    single process the 2 files are searched one after the other.
    """
    return max(1, usearch_global_jobs(threads) - 1)


def usearch_global_mem_mb(input_mb, db_mb, threads):
    """
    Memory of the usearch_global processes in search_taxdb. Each process loads the database
    (1.05 x UDB size), and memory then grows with the number of queries searched, by roughly
    2.4 x UDB size for every e-fold increase in queries (~1500 bytes per query) beyond ~500,
    fx ~19 GB after 3,000 and an estimated ~40 GB after 40,000 queries for SILVA 138.1 NR99
    (3.4 GB UDB). SLURM also counts the page cache from reading the database file (shared by
    all processes), hence + 1 x UDB size.
    """
    jobs = usearch_global_jobs(threads)
    files = usearch_global_splits(threads) + 1
    queries_per_file = input_mb * 1024**2 / 1500 / files
    per_job = db_mb * (1.05 + 2.4 * math.log(1 + queries_per_file / 500))
    return 512 + db_mb + jobs * per_job
