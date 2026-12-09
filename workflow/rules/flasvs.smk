# Generation of FLASVs: orient, dereplicate, denoise, and find the longest sequences.
# Optionally add 99% OTU clusters (autotax.bash -c) and/or merge with an existing
# FLASV database (autotax.bash -d). Commands are identical to those in autotax.bash.


rule orient:
    input:
        fasta=config["input"],
        db=config["silva_udb"],
    output:
        tmp("fSSUs_oriented.fa"),
    log:
        logpath("orient"),
    benchmark:
        benchpath("orient")
    threads: 1
    resources:
        # the database is loaded into memory, and SLURM also counts the page cache from reading it
        mem_mb=lambda wc, input, attempt: retry(1024 + 1.2 * size_mb(input.db), attempt),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.02 * size_mb(input.fasta), attempt
        ),
    shell:
        # note: threads must be set to 1 to make sure ordering is the same between runs
        "usearch -orient {input.fasta} -db {input.db} -fastaout {output} -threads 1 -quiet > {log} 2>&1"


rule derep:
    input:
        fasta=tmp("fSSUs_oriented.fa"),
    output:
        tmp("uniques_wsize.fa"),
    log:
        logpath("derep"),
    benchmark:
        benchpath("derep")
    threads: 1
    resources:
        mem_mb=lambda wc, input, attempt: retry(
            512 + 1.5 * size_mb(input.fasta), attempt
        ),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.01 * size_mb(input.fasta), attempt
        ),
    shell:
        # note: threads must be set to 1 to make sure ordering is the same between runs
        "usearch -fastx_uniques {input.fasta} -fastaout {output} -sizeout -minuniquesize 1 -strand plus -relabel preFLASV -threads 1 -quiet > {log} 2>&1"


rule denoise:
    input:
        fasta=tmp("uniques_wsize.fa"),
    output:
        tmp("preFLASVs.fa"),
    log:
        logpath("denoise"),
    benchmark:
        benchpath("denoise")
    threads: 1
    params:
        minsize=config["denoise_minsize"],
    resources:
        # all sequences are loaded into memory, but only those with abundance >= minsize
        # are denoised, which takes time proportional to the square of their number
        # (28 hours for 233,514 of 2.9 million uniques, 5.2 million input sequences)
        mem_mb=lambda wc, input, attempt: retry(
            512 + 1.2 * size_mb(input.fasta) + 0.02 * abundant_uniques(input.fasta),
            attempt,
        ),
        runtime=lambda wc, input, attempt: retry(
            10 + 6e-8 * abundant_uniques(input.fasta) ** 2, attempt
        ),
    shell:
        # Denoise with UNOISE3 accepting sequences seen only twice (see article supplementary for why this is acceptable)
        "usearch -unoise3 {input.fasta} -zotus {output} -minsize {params.minsize} > {log} 2>&1"


rule find_longest:
    input:
        fasta=tmp("preFLASVs.fa"),
        script=script("rename_flasvs.R"),
    output:
        tmp("FLASVs_longest.fa"),
    log:
        logpath("find_longest"),
    benchmark:
        benchpath("find_longest")
    threads: config["max_threads"]
    resources:
        mem_mb=lambda wc, input, attempt: retry(
            512 + 10 * size_mb(input.fasta), attempt
        ),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.1 * size_mb(input.fasta), attempt
        ),
    shell:
        """
        (
        findLongSeqs {input.fasta} {output} {threads}
        #Rename with new ID's to "FLASV(ID).(length)" fx: "FLASV1.1413"
        Rscript {input.script} {output}
        ) > {log} 2>&1
        """


########## optional: add 99% OTU clusters on top (autotax.bash -c) ##########
rule otu_cluster:
    input:
        fasta=tmp("uniques_wsize.fa"),
    output:
        tmp("FL-OTUs.fa"),
    log:
        logpath("otu_cluster"),
    benchmark:
        benchpath("otu_cluster")
    threads: 1
    params:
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
          -id 0.99 \
          -maxrejects {params.maxrejects} \
          -sortedby size \
          -centroids {output} \
          > {log} 2>&1
        """


rule otu_chimeras:
    input:
        fasta=tmp("FL-OTUs.fa"),
        db=tmp("FLASVs_longest.fa"),
    output:
        tmp("FL-OTUs-chimeras.fa"),
    log:
        logpath("otu_chimeras"),
    benchmark:
        benchpath("otu_chimeras")
    threads: 1
    resources:
        mem_mb=lambda wc, input, attempt: retry(
            512 + 5 * size_mb(input.fasta, input.db), attempt
        ),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.05 * size_mb(input.fasta) * size_mb(input.db), attempt
        ),
    shell:
        """
        usearch -uchime2_ref \
          {input.fasta} \
          -db {input.db} \
          -strand plus \
          -mode sensitive \
          -chimeras {output} \
          -quiet \
          > {log} 2>&1
        """


rule otu_filter_chimeras:
    input:
        fasta=tmp("FL-OTUs-chimeras.fa"),
        db=tmp("FL-OTUs.fa"),
    output:
        tmp("FL-OTUs-CF.fa"),
    log:
        logpath("otu_filter_chimeras"),
    benchmark:
        benchpath("otu_filter_chimeras")
    threads: 1
    resources:
        mem_mb=lambda wc, input, attempt: retry(
            512 + 3 * size_mb(input.fasta, input.db), attempt
        ),
        runtime=lambda wc, input, attempt: retry(
            10 + 0.1 * size_mb(input.fasta, input.db), attempt
        ),
    shell:
        """
        usearch -search_exact \
          {input.fasta} \
          -db {input.db} \
          -strand plus \
          -dbnotmatched {output} \
          -quiet \
          > {log} 2>&1
        """


rule otu_add:
    input:
        fasta=tmp("FL-OTUs-CF.fa"),
        db=tmp("FLASVs_longest.fa"),
        script=script("add_flasvs.R"),
    output:
        tmp("FLASVs_wclusters.fa"),
    log:
        logpath("otu_add"),
    benchmark:
        benchpath("otu_add")
    threads: config["max_threads"]
    resources:
        mem_mb=lambda wc, input, threads, attempt: retry(
            1024 + threads * (16 + 15 * size_mb(input.fasta, input.db)), attempt
        ),
        runtime=lambda wc, input, threads, attempt: retry(
            10 + 0.5 * size_mb(input.fasta) * size_mb(input.db) / threads, attempt
        ),
    shell:
        "Rscript {input.script} {input.fasta} {input.db} {output} {threads} > {log} 2>&1"


########## optional: merge with existing FLASV database (autotax.bash -d) ##########
rule flasvdb_add:
    input:
        fasta=new_flasvs(),
        db=config["flasvdb"] or [],
        script=script("add_flasvs.R"),
    output:
        flasvs=tmp("FLASVs_wdb.fa"),
        allnew=out("allNewFLASVs.fa"),
    log:
        logpath("flasvdb_add"),
    benchmark:
        benchpath("flasvdb_add")
    threads: config["max_threads"]
    resources:
        mem_mb=lambda wc, input, threads, attempt: retry(
            1024 + threads * (16 + 15 * size_mb(input.fasta, input.db)), attempt
        ),
        runtime=lambda wc, input, threads, attempt: retry(
            10 + 0.5 * size_mb(input.fasta) * size_mb(input.db) / threads, attempt
        ),
    shell:
        """
        (
        cp {input.fasta} {output.allnew}
        Rscript {input.script} {input.fasta} {input.db} {output.flasvs} {threads}
        ) > {log} 2>&1
        """


localrules:
    flasvs,


rule flasvs:
    input:
        tmp("FLASVs_wdb.fa") if config["flasvdb"] else new_flasvs(),
    output:
        tmp("FLASVs.fa"),
    log:
        logpath("flasvs"),
    shell:
        "cp {input} {output} > {log} 2>&1"
