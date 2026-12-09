# Alignment, taxonomy search in SILVA+typestrains, de novo clustering, and merging of taxonomy.
# Commands are identical to those in autotax.bash.

# usearch_global searches. For SILVA the top hit is used, whereas for the type strain
# database all references with >=98.7% identity are found
SEARCH_ARGS = {
    "SILVA": "-top_hit_only -strand plus -id 0",
    "typestrains": "-strand plus -id 0.987",
}
SEARCH_DB = {
    "SILVA": config["silva_udb"],
    "typestrains": config["typestrains_udb"],
}

# de novo clustering with identity thresholds based on Yarza et al, 2014 using cluster_smallmem
# (no multithread support) to preserve order of input sequences.
CLUSTER_ID = {
    "FLASV-S": "0.987",  # Species
    "S-G": "0.945",  # Genus
    "G-F": "0.865",  # Family
    "F-O": "0.82",  # Order
    "O-C": "0.785",  # Class
    "C-P": "0.75",  # Phylum
}


wildcard_constraints:
    db="|".join(SEARCH_ARGS),
    rank="|".join(CLUSTER_ID),


rule sina_align:
    input:
        fasta=tmp("FLASVs.fa"),
        db=config["silva_db"],
    output:
        aln=tmp("FLASVs_SILVA_aln.fa"),
        log=tmp("sinaAlign_log.txt"),
    log:
        logpath("sina_align"),
    benchmark:
        benchpath("sina_align")
    threads: config["max_threads"]
    resources:
        mem_mb=lambda wc, input, threads, attempt: retry(
            # SLURM also counts the page cache of the alignment written (~35 x input size)
            1024 + 11 * size_mb(input.db) + 75 * threads + 60 * size_mb(input.fasta),
            attempt,
        ),
        runtime=lambda wc, input, threads, attempt: retry(
            10 + 12 * size_mb(input.fasta) / threads, attempt
        ),
    shell:
        """
        sina \
          -i {input.fasta} \
          -o {output.aln} \
          -r {input.db} \
          --threads {threads} \
          --log-file {output.log} \
          > {log} 2>&1
        """


rule trim_strip_alignment:
    input:
        fasta=tmp("FLASVs_SILVA_aln.fa"),
    output:
        tmp("FLASVs_SILVA_aln_trimmed.fa"),
    log:
        logpath("trim_strip_alignment"),
    benchmark:
        benchpath("trim_strip_alignment")
    threads: 1
    resources:
        mem_mb=lambda wc, input, attempt: retry(256 + 2 * size_mb(input.fasta), attempt),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.01 * size_mb(input.fasta), attempt
        ),
    shell:
        """
        #trim sequences and strip alignment gaps
        awk '!/^>/ {{$0=substr($0, 1048, 41788)}}1' {input.fasta} > {output}
        usearch -quiet -fasta_stripgaps {output} -fastaout {output}.tmp.fa > {log} 2>&1 \
          && mv {output}.tmp.fa {output}
        """


rule sort_flasvs:
    input:
        fasta=tmp("FLASVs_SILVA_aln_trimmed.fa"),
        script=script("sort_flasvs.R"),
    output:
        tmp("FLASVs_SILVA_aln_trimmed_sorted.fa"),
    log:
        logpath("sort_flasvs"),
    benchmark:
        benchpath("sort_flasvs")
    threads: 1
    resources:
        mem_mb=lambda wc, input, attempt: retry(
            512 + 10 * size_mb(input.fasta), attempt
        ),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.1 * size_mb(input.fasta), attempt
        ),
    shell:
        "Rscript {input.script} {input.fasta} {output} > {log} 2>&1"


rule search_taxdb:
    input:
        fasta=tmp("FLASVs_SILVA_aln_trimmed_sorted.fa"),
        db=lambda wc: SEARCH_DB[wc.db],
    output:
        tmp("tax_{db}.txt"),
    log:
        logpath("search_taxdb", "{db}"),
    benchmark:
        benchpath("search_taxdb", "{db}")
    threads: config["max_threads"]
    params:
        args=lambda wc: SEARCH_ARGS[wc.db],
        jobsize=config["usearch_global_jobsize"],
        jobs=lambda wc, threads: usearch_global_jobs(threads),
        splits=lambda wc, threads: usearch_global_splits(threads),
        maxrejects=config["maxrejects"],
    resources:
        mem_mb=lambda wc, input, threads, attempt: retry(
            usearch_global_mem_mb(size_mb(input.fasta), size_mb(input.db), threads),
            attempt,
        ),
        runtime=lambda wc, input, threads, attempt: retry(
            10
            + size_mb(input.fasta)
            * (60 + 0.1 * size_mb(input.db))
            / (usearch_global_jobs(threads) * config["usearch_global_jobsize"]),
            attempt,
        ),
    shell:
        """
        (
        #usearch -usearch_global does not scale linearly with the number of threads,
        #it's much faster to split into smaller jobs and run in parallel using
        #GNU parallel, then concatenate tables afterwards
        jobs={params.jobs}

        #create and/or clear a temporary folder for split input files
        tmpsplitdir="{output}_tmpsplit"
        rm -rf "$tmpsplitdir"
        mkdir -p "$tmpsplitdir"
        #minus 1 job because of leftover seqs from equal split
        usearch -fastx_split {input.fasta} \
          -splits {params.splits} \
          -outname "${{tmpsplitdir}}/seqs_@.fa" \
          -quiet

        find "$tmpsplitdir" -type f -name 'seqs_*.fa' |\
          parallel -j $jobs --progress usearch -usearch_global {{}} \
            -db {input.db} \
            -maxaccepts 0 \
            -maxrejects {params.maxrejects} \
            {params.args} \
            -blast6out "{{.}}.b6" \
            -threads {params.jobsize} \
            -quiet

        find "$tmpsplitdir" \
          -type f \
          -name '*.b6' \
          -exec cat > "$tmpsplitdir/combined.txt" {{}} +

        sort -V "$tmpsplitdir/combined.txt" > {output}

        rm -rf "$tmpsplitdir"
        ) > {log} 2>&1
        """


rule cluster_denovo:
    input:
        fasta=tmp("FLASVs_SILVA_aln_trimmed_sorted.fa"),
    output:
        uc=tmp("SILVA_{rank}.txt"),
        centroids=tmp("SILVA_{rank}_centroids.fa"),
    log:
        logpath("cluster_denovo", "{rank}"),
    benchmark:
        benchpath("cluster_denovo", "{rank}")
    threads: 1
    params:
        id=lambda wc: CLUSTER_ID[wc.rank],
        maxrejects=config["maxrejects"],
    resources:
        mem_mb=lambda wc, input, attempt: retry(512 + 5 * size_mb(input.fasta), attempt),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.2 * size_mb(input.fasta) ** 2, attempt
        ),
    shell:
        """
        usearch -cluster_smallmem \
          {input.fasta} \
          -id {params.id} \
          -maxrejects {params.maxrejects} \
          -uc {output.uc} \
          -centroids {output.centroids} \
          -sortedby other \
          > {log} 2>&1
        """


MERGE_OUTPUTS = [
    "tax_typestrains.csv",
    "tax_SILVA.csv",
    "tax_slv_typestr.csv",
    "tax_denovo.csv",
    "tax_complete.csv",
    "FLASVs_w_sintax.fa",
    "tax_complete_qiime.txt",
    "FLASVs_w_dada2.fa",
]


rule merge_taxonomy:
    input:
        expand(tmp("tax_{db}.txt"), db=SEARCH_ARGS),
        expand(tmp("SILVA_{rank}.txt"), rank=CLUSTER_ID),
        REPLACEMENT_FILES,
        fasta=tmp("FLASVs.fa"),
        script=script("merge_taxonomy.R"),
    output:
        [out(f) for f in MERGE_OUTPUTS],
    log:
        logpath("merge_taxonomy"),
    benchmark:
        benchpath("merge_taxonomy")
    threads: 1
    params:
        tmp_dir=lambda wc, input: os.path.dirname(input.fasta),
        out_dir=lambda wc, output: os.path.dirname(output[0]),
        prefix=config["denovo_prefix"],
    resources:
        mem_mb=lambda wc, input, attempt: retry(
            1024 + 20 * size_mb(input.fasta), attempt
        ),
        runtime=lambda wc, input, attempt: retry(10 + size_mb(input.fasta), attempt),
    shell:
        # a file named "polyphyletics.log" is also written to the output folder if any taxa had more than one parent
        "Rscript {input.script} {params.tmp_dir} {params.out_dir} {params.prefix} > {log} 2>&1"


localrules:
    copy_flasvs,


rule copy_flasvs:
    input:
        tmp("FLASVs.fa"),
    output:
        out("FLASVs.fa"),
    log:
        logpath("copy_flasvs"),
    shell:
        "cp {input} {output} > {log} 2>&1"
