#!/usr/bin/env bats
# Unit tests for the Snakemake workflow, equivalent to those in tests.bats.
# Each step (rule) is run separately on the input files from a previous, verified run,
# and the result is compared to the verified run, exactly like in tests.bats.
# Requires snakemake and apptainer in $PATH, and the reference databases (see README).
# Run from the root of the repository with: bats -t tests_snakemake.bats

setup_file() {
  #same defaults as in autotax.bash
  export silva_db=$(realpath -m ${silva_db:-"refdatabases/SILVA_138.1_SSURef_NR99_12_06_20_opt.arb"})
  export silva_udb=$(realpath -m ${silva_udb:-"refdatabases/SILVA_138.1_SSURef_NR99_tax_silva.udb"})
  export typestrains_udb=$(realpath -m ${typestrains_udb:-"refdatabases/SILVA_138.1_SSURef_NR99_tax_silva_typestrains.udb"})
  export maxthreads=${maxthreads:-$(($(nproc)-2))}

  #ALL WITH / AT THE END!!
  export repo_dir="${PWD}/"
  export test_dir="${repo_dir}test/"
  export verified_run_dir="${test_dir}verified_run/"
  export test_run_dir="${test_dir}snakemake_run/"
  export example_data_dir="${test_dir}example_data/"

  #share the container image between test runs instead of pulling it for each
  export apptainer_prefix="${apptainer_prefix:-${repo_dir}.snakemake/singularity}"

  rm -rf "$test_run_dir"
  mkdir -p "$test_run_dir"
  if [ ! -d "$verified_run_dir" ] || [ ! -d "$example_data_dir" ]
  then
    unzip -o "${test_dir}testdata_SILVA138.1.zip" -d "$test_dir"
  fi

  #The files in verified_run/output/ do not correspond to verified_run/temp/ (which is
  #why tests.bats doesn't compare them). Instead generate the expected output by running
  #the mergeTaxonomy function from autotax.bash in the same container on verified_run/temp/
  export bash_reference_dir="${test_run_dir}bash_reference/"
  local container=$(grep -oP '^container:\s*"\K[^"]+' "${repo_dir}config/config.yaml")
  mkdir -p "${bash_reference_dir}output"
  (
    cd "$bash_reference_dir"
    apptainer exec --bind "$repo_dir" "$container" bash -c \
      "source '${repo_dir}autotax.bash' && mergeTaxonomy -t '${verified_run_dir}temp' -o output -p denovo"
  ) > "${bash_reference_dir}mergeTaxonomy.log" 2>&1
}

#files output by the merge_taxonomy rule (and mergeTaxonomy in autotax.bash)
merge_outputs=(tax_typestrains.csv tax_SILVA.csv tax_slv_typestr.csv tax_denovo.csv tax_complete.csv FLASVs_w_sintax.fa tax_complete_qiime.txt FLASVs_w_dada2.fa)

#run snakemake in a separate working directory for each test
#usage: smk <workdir> [snakemake options, targets, and key=value config settings]
smk() {
  local workdir=$1
  shift
  local opts=()
  local conf=()
  for arg in "$@"
  do
    if [[ "$arg" != -* && "$arg" == *=* ]]
    then
      conf+=("$arg")
    else
      opts+=("$arg")
    fi
  done
  snakemake \
    --snakefile "${repo_dir}workflow/Snakefile" \
    --configfile "${repo_dir}config/config.yaml" \
    --directory "$workdir" \
    --apptainer-prefix "$apptainer_prefix" \
    --cores "$maxthreads" \
    --show-failed-logs \
    "${opts[@]}" \
    --config \
      input="${example_data_dir}5k_fSSUs.fa" \
      silva_db="$silva_db" \
      silva_udb="$silva_udb" \
      typestrains_udb="$typestrains_udb" \
      max_threads="$maxthreads" \
      tmp_dir=temp \
      output_dir=output \
      log_dir=logs \
      "${conf[@]}"
}

#run a single rule on input files from the verified run (copied into <workdir>/temp)
#usage: run_rule <rule> <workdir> <files to copy from verified_run/temp/> -- [snakemake options and targets]
run_rule() {
  local rule=$1
  local workdir=$2
  shift 2
  mkdir -p "${workdir}temp"
  while [ "$1" != "--" ]
  do
    cp "${verified_run_dir}temp/$1" "${workdir}temp/"
    shift
  done
  shift
  smk "$workdir" --allowed-rules="$rule" "$@"
}

@test "Workflow passes linting" {
  run smk "${test_run_dir}lint/" --lint
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Dry run with default settings" {
  run smk "${test_run_dir}dryrun/" -n --quiet rules
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
  [[ "$output" == *"total                      19"* ]]
}

@test "Dry run with -c and -d (cluster and FLASV database)" {
  run smk "${test_run_dir}dryrun/" -n --quiet rules \
    cluster=True flasvdb="${verified_run_dir}temp/FLASVs.fa"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
  [[ "$output" == *"otu_add"* ]]
  [[ "$output" == *"flasvdb_add"* ]]
}

@test "Error if database files are missing" {
  run smk "${test_run_dir}dryrun/" -n silva_udb="${test_run_dir}nonexistent.udb"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 1 ]
  [[ "$output" == *"database files were not found"* ]]
}

@test "Error if config is invalid" {
  run smk "${test_run_dir}dryrun/" -n denoise_minsize=notanumber
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 1 ]
}

@test "Resources scale with input size" {
  #memory and runtime are calculated from the input file size and shown in a dry-run
  local small="${test_run_dir}resources_small/"
  local large="${test_run_dir}resources_large/"
  mkdir -p "${small}temp" "${large}temp"
  head -n 2 "${verified_run_dir}temp/fSSUs_oriented.fa" > "${small}temp/fSSUs_oriented.fa"
  for i in {1..20}; do cat "${verified_run_dir}temp/fSSUs_oriented.fa"; done > "${large}temp/fSSUs_oriented.fa"

  run smk "$small" -n --allowed-rules=derep temp/uniques_wsize.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
  local mem_small=$(echo "$output" | grep -o "mem_mb=[0-9]*" | head -n 1 | cut -d= -f2)

  run smk "$large" -n --allowed-rules=derep temp/uniques_wsize.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
  local mem_large=$(echo "$output" | grep -o "mem_mb=[0-9]*" | head -n 1 | cut -d= -f2)

  echo "mem_mb small: $mem_small, large: $mem_large" >&2
  [ -n "$mem_small" ]
  [ "$mem_large" -gt "$mem_small" ]
}

@test "Step: Orient" {
  local wd="${test_run_dir}orient/"
  local out=temp/fSSUs_oriented.fa

  run run_rule orient "$wd" -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #expect identical result compared to a previous, verified run
  run diff -q ${wd}$out ${verified_run_dir}$out
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Dereplication" {
  local wd="${test_run_dir}derep/"
  local out=temp/uniques_wsize.fa

  run run_rule derep "$wd" fSSUs_oriented.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  run diff -q ${wd}$out ${verified_run_dir}$out
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Denoise" {
  local wd="${test_run_dir}denoise/"
  local out=temp/preFLASVs.fa

  run run_rule denoise "$wd" uniques_wsize.fa -- "$out" denoise_minsize=2
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  run diff -q ${wd}$out ${verified_run_dir}$out
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Find longest and rename" {
  local wd="${test_run_dir}find_longest/"
  local out=temp/FLASVs_longest.fa

  run run_rule find_longest "$wd" preFLASVs.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  run diff -q ${wd}$out ${verified_run_dir}temp/FLASVs.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step (optional): Add additional FLASVs to DB" {
  #add identical, already generated FLASVs, and expect no new unique/redundant FLASVs
  local wd="${test_run_dir}flasvdb_add_identical/"
  local out=temp/FLASVs_wdb.fa
  mkdir -p "${wd}temp"
  cp "${verified_run_dir}temp/FLASVs.fa" "${wd}temp/FLASVs_longest.fa"

  run smk "$wd" --allowed-rules=flasvdb_add "$out" \
    flasvdb="${verified_run_dir}temp/FLASVs.fa"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #expect no difference between input and output as input+db are the same file
  run diff -q ${wd}$out ${verified_run_dir}temp/FLASVs.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #the FLASVs generated from the input data are also copied to the output folder
  run diff -q ${wd}output/allNewFLASVs.fa ${verified_run_dir}temp/FLASVs.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #add new unique fSSUs
  local wd="${test_run_dir}flasvdb_add_addons/"
  mkdir -p "${wd}temp"
  cp "${example_data_dir}100_addon_FLASVs.fa" "${wd}temp/FLASVs_longest.fa"

  run smk "$wd" --allowed-rules=flasvdb_add "$out" \
    flasvdb="${verified_run_dir}temp/FLASVs.fa"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #expect identical result compared to a previous, verified run
  run diff -q ${wd}$out ${verified_run_dir}FLASVs_waddons.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Global alignment against SILVA" {
  local wd="${test_run_dir}sina_align/"
  local out=temp/FLASVs_SILVA_aln.fa

  run run_rule sina_align "$wd" FLASVs.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #due to multithreading, the output can be sorted differently between runs
  run diff -q <(sort -V ${wd}$out) <(sort -V ${verified_run_dir}$out)
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Trim and strip alignment" {
  local wd="${test_run_dir}trim_strip_alignment/"
  local out=temp/FLASVs_SILVA_aln_trimmed.fa

  run run_rule trim_strip_alignment "$wd" FLASVs_SILVA_aln.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #due to multithreading, the output is sorted differently between runs
  run diff -q <(sort -V ${wd}$out) <(sort -V ${verified_run_dir}$out)
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Sort FLASVs by ID (i.e. highest coverage)" {
  local wd="${test_run_dir}sort_flasvs/"
  local out=temp/FLASVs_SILVA_aln_trimmed_sorted.fa

  run run_rule sort_flasvs "$wd" FLASVs_SILVA_aln_trimmed.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  run diff -q ${wd}$out ${verified_run_dir}$out
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Obtaining the taxonomy of the best hit in the SILVA database" {
  local wd="${test_run_dir}search_taxdb_SILVA/"
  local out=temp/tax_SILVA.txt

  run run_rule search_taxdb "$wd" FLASVs_SILVA_aln_trimmed_sorted.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #due to multithreading, the output can be sorted differently between runs
  run diff -q <(sort -V ${wd}$out) <(sort -V ${verified_run_dir}$out)
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Obtaining the taxonomy of species (>98.7% id) in the SILVA typestrains database" {
  local wd="${test_run_dir}search_taxdb_typestrains/"
  local out=temp/tax_typestrains.txt

  run run_rule search_taxdb "$wd" FLASVs_SILVA_aln_trimmed_sorted.fa -- "$out"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #due to multithreading, the output can be sorted differently between runs
  run diff -q <(sort -V ${wd}$out) <(sort -V ${verified_run_dir}$out)
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

#de novo clustering at each taxonomic level, "rank" is named after the files in temp/
cluster_test() {
  local rank=$1
  local wd="${test_run_dir}cluster_denovo_${rank}/"
  local out=temp/SILVA_${rank}.txt
  local centroids=temp/SILVA_${rank}_centroids.fa

  run run_rule cluster_denovo "$wd" FLASVs_SILVA_aln_trimmed_sorted.fa -- "$out" "$centroids"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #expect identical result compared to a previous, verified run
  run diff -q ${wd}$out ${verified_run_dir}$out
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  run diff -q ${wd}$centroids ${verified_run_dir}$centroids
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Step: Cluster at species level" {
  cluster_test FLASV-S
}

@test "Step: Cluster at genus level" {
  cluster_test S-G
}

@test "Step: Cluster at family level" {
  cluster_test G-F
}

@test "Step: Cluster at order level" {
  cluster_test F-O
}

@test "Step: Cluster at class level" {
  cluster_test O-C
}

@test "Step: Cluster at phylum level" {
  cluster_test C-P
}

@test "Step: Merge and output taxonomy" {
  local wd="${test_run_dir}merge_taxonomy/"

  run run_rule merge_taxonomy "$wd" \
    FLASVs.fa tax_SILVA.txt tax_typestrains.txt \
    SILVA_FLASV-S.txt SILVA_S-G.txt SILVA_G-F.txt SILVA_F-O.txt SILVA_O-C.txt SILVA_C-P.txt \
    -- merge_taxonomy
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #expect identical result compared to mergeTaxonomy from autotax.bash
  for f in "${merge_outputs[@]}"
  do
    run diff -q ${wd}output/$f ${bash_reference_dir}output/$f
    echo "$output" >&2 #redirect to stderr for debugging
    [ "$status" -eq 0 ]
  done
}

@test "Full workflow: identical results compared to a previous, verified run" {
  local wd="${test_run_dir}full/"

  run smk "$wd"
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #files that are sorted differently between runs due to multithreading
  for f in temp/FLASVs_SILVA_aln.fa temp/FLASVs_SILVA_aln_trimmed.fa temp/tax_SILVA.txt temp/tax_typestrains.txt
  do
    run diff -q <(sort -V ${wd}$f) <(sort -V ${verified_run_dir}$f)
    echo "$output" >&2 #redirect to stderr for debugging
    [ "$status" -eq 0 ]
  done

  for f in temp/fSSUs_oriented.fa temp/uniques_wsize.fa temp/preFLASVs.fa temp/FLASVs.fa \
    temp/FLASVs_SILVA_aln_trimmed_sorted.fa \
    temp/SILVA_FLASV-S.txt temp/SILVA_S-G.txt temp/SILVA_G-F.txt temp/SILVA_F-O.txt temp/SILVA_O-C.txt temp/SILVA_C-P.txt
  do
    run diff -q ${wd}$f ${verified_run_dir}$f
    echo "$output" >&2 #redirect to stderr for debugging
    [ "$status" -eq 0 ]
  done

  #expect identical result compared to mergeTaxonomy from autotax.bash
  for f in "${merge_outputs[@]}"
  do
    run diff -q ${wd}output/$f ${bash_reference_dir}output/$f
    echo "$output" >&2 #redirect to stderr for debugging
    [ "$status" -eq 0 ]
  done

  run diff -q ${wd}output/FLASVs.fa ${verified_run_dir}temp/FLASVs.fa
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]
}

@test "Full workflow in cluster mode (SLURM)" {
  if [ -z "$(which sbatch)" ]
  then
    skip "SLURM not available"
  fi
  if [ -z "$(sinfo -h -N -o %t | grep -E '^(idle|mix|alloc)$')" ]
  then
    skip "No available SLURM nodes"
  fi
  local wd="${test_run_dir}full_slurm/"

  run smk "$wd" \
    --executor slurm \
    --jobs 20 \
    --retries 1 \
    --slurm-keep-successful-logs
  echo "$output" >&2 #redirect to stderr for debugging
  [ "$status" -eq 0 ]

  #the result must be identical to running locally
  for f in temp/FLASVs.fa temp/FLASVs_SILVA_aln_trimmed_sorted.fa
  do
    run diff -q ${wd}$f ${verified_run_dir}$f
    echo "$output" >&2 #redirect to stderr for debugging
    [ "$status" -eq 0 ]
  done

  for f in "${merge_outputs[@]}"
  do
    run diff -q ${wd}output/$f ${bash_reference_dir}output/$f
    echo "$output" >&2 #redirect to stderr for debugging
    [ "$status" -eq 0 ]
  done
}
