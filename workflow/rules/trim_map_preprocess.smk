# Rules for primary processing of raw data: trim, align, and recal
raw_map_bam = (
    os.path.join(output_bamdir, "preprocessing", "fastq_units", "{samples}.raw_map.bam")
    if FASTQ_UNITS
    else os.path.join(output_bamdir, "preprocessing", "{samples}.raw_map.bam")
)
raw_map_bai = (
    os.path.join(output_bamdir, "preprocessing", "fastq_units", "{samples}.raw_map.bai")
    if FASTQ_UNITS
    else os.path.join(output_bamdir, "preprocessing", "{samples}.raw_map.bai")
)
bwa_map_bam = os.path.join(output_bamdir, "preprocessing", "{samples}.bwa_map.bam")

rule bam2fastq:
    """
    Convert BAM files to paired FASTQ.
    A few of the QC tools run directly on fastq files (kraken and
    fastqscreen, maybe others?).  When starting the pipeline from BAMs,
    this rule ensures that a fastq is also available.  The 'ancient' tag
    on the input BAM ensures that this rule is not run unnecessarily when
    re-starting the pipeline after an error.
    @Input:
        BAM file (scatter)
    @Output:
        Paired FASTQ files
    """
    input:
        bam = ancient(os.path.join(input_bamdir, "{samples}.input.bam")),
    output:
        r1 = os.path.join(input_fqdir, "{samples}.R1.fastq.gz"),
        r2 = os.path.join(input_fqdir, "{samples}.R2.fastq.gz"),
        orphans = temp(os.path.join(input_fqdir, "{samples}.orphans.fastq.gz")),
    params:
        genome = config['references']['GENOME'],
        ver_gatk = config['tools']['gatk4']['version'],
        rname = 'bam2fastq',
        set_tmp = lambda w: set_tmp()
    envmodules:
        config['tools']['gatk4']['modname']
    container:
        config['images']['wes_base']
    shell: """
    # Setups temporary directory for
    # intermediate files with built-in
    # mechanism for deletion on exit
    {params.set_tmp}

    mkdir -p fastqs
    gatk SamToFastq \\
        --INPUT {input.bam} \\
        --FASTQ {output.r1} \\
        --SECOND_END_FASTQ {output.r2} \\
        --UNPAIRED_FASTQ {output.orphans} \\
        --TMP_DIR ${{tmp}} \\
        -R {params.genome}
    """


rule trimmomatic:
    """
    Data-processing step to remove adapter sequences and perform quality trimming
    prior to alignment the reference genome.  Adapters are composed of synthetic
    sequences and should be removed prior to alignment.
    @Input:
        Raw FastQ file (scatter)
    @Output:
        Trimmed FastQ file
    """
    input:
        r1 = os.path.join(input_fqdir, "{samples}.R1.fastq.gz"),
        r2 = os.path.join(input_fqdir, "{samples}.R2.fastq.gz")
    output:
        one = temp(os.path.join(output_fqdir, "{samples}.R1.trimmed.fastq.gz")),
        two = temp(os.path.join(output_fqdir, "{samples}.R1.trimmed.unpair.fastq.gz")),
        three = temp(os.path.join(output_fqdir, "{samples}.R2.trimmed.fastq.gz")),
        four = temp(os.path.join(output_fqdir, "{samples}.R2.trimmed.unpair.fastq.gz"))
    params:
        adapterfile = config['references']['trimmomatic.adapters'],
        ver = config['tools']['trimmomatic']['version'],
        rname = 'trimmomatic'
    envmodules:
        config['tools']['trimmomatic']['modname']
    container:
        config['images']['wes_base']
    threads: 24
    shell: """
    myoutdir="$(dirname {output.one})"
    if [ ! -d "$myoutdir" ]; then mkdir -p "$myoutdir"; fi
    trimmomatic PE \\
        -threads {threads} \\
        -phred33 \\
        {input.r1} {input.r2} \\
        {output.one} {output.two} \\
        {output.three} {output.four} \\
        ILLUMINACLIP:{params.adapterfile}:3:30:10 \\
        LEADING:10 \\
        TRAILING:10 \\
        SLIDINGWINDOW:4:20 \\
        MINLEN:20
    """


rule bwa_mem:
    """
    Map trimmed paired reads to the reference genome using the 'bwa' aligner.
    @Input:
        One pair of FASTQ files (scatter)
    @Output:
        Aligned reads in BAM format
    """
    input:
        os.path.join(output_fqdir, "{samples}.R1.trimmed.fastq.gz"),
        os.path.join(output_fqdir, "{samples}.R2.trimmed.fastq.gz")
    output:
        temp(bwa_map_bam)
    params:
        genome = config['references']['BWAGENOME'],
        sample = "{samples}",
        ver_samtools = config['tools']['samtools']['version'],
        ver_bwa = config['tools']['bwa']['version'],
        rname = 'bwamem'
    envmodules:
       config['tools']['samtools']['modname'],
       config['tools']['bwa']['modname']
    container:
        config['images']['wes_base']
    threads: 24
    shell: """
    myoutdir="$(dirname {output})"
    if [ ! -d "$myoutdir" ]; then mkdir -p "$myoutdir"; fi
    bwa mem -M \\
        -R \'@RG\\tID:{params.sample}\\tSM:{params.sample}\\tPL:illumina\\tLB:{params.sample}\\tPU:{params.sample}\\tCN:hgsc\\tDS:wes\' \\
        -t {threads} \\
        {params.genome} \\
        {input} | \\
    samtools sort -@12 -m 4G - -o {output}
    """


if not FASTQ_UNITS:
    rule markduplicates:
        """
        Mark duplicate reads after BWA alignment for one biological sample.
        """
        input:
            bam = bwa_map_bam
        output:
            bam = raw_map_bam,
            metrics = os.path.join(output_qcdir, "MarkDuplicates", "{samples}.markduplicates_metrics.txt")
        params:
            set_tmp = lambda w: set_tmp(),
            ver_gatk = config['tools']['gatk4']['version'],
            rname = 'markduplicates'
        envmodules:
            config['tools']['gatk4']['modname']
        container:
            config['images']['wes_base']
        shell: """
        {params.set_tmp}
        mkdir -p "$(dirname {output.bam})" "$(dirname {output.metrics})"
        gatk --java-options '-Xmx48g' MarkDuplicates \\
            --INPUT {input.bam} \\
            --OUTPUT {output.bam} \\
            --METRICS_FILE {output.metrics} \\
            --TMP_DIR ${{tmp}}
        """


if FASTQ_UNITS:
    rule trimmomatic_fastq_unit:
        """
        Trim each FASTQ unit separately so downstream alignments keep one read
        group per sequencing unit.
        """
        input:
            r1 = lambda w: fastq_for_unit(FASTQ_UNITS, w.samples, w.units, "r1"),
            r2 = lambda w: fastq_for_unit(FASTQ_UNITS, w.samples, w.units, "r2")
        output:
            one = temp(os.path.join(output_fqdir, "fastq_units", "{samples}", "{units}.R1.trimmed.fastq.gz")),
            two = temp(os.path.join(output_fqdir, "fastq_units", "{samples}", "{units}.R1.trimmed.unpair.fastq.gz")),
            three = temp(os.path.join(output_fqdir, "fastq_units", "{samples}", "{units}.R2.trimmed.fastq.gz")),
            four = temp(os.path.join(output_fqdir, "fastq_units", "{samples}", "{units}.R2.trimmed.unpair.fastq.gz"))
        params:
            adapterfile = config['references']['trimmomatic.adapters'],
            ver = config['tools']['trimmomatic']['version'],
            rname = 'trimmomatic_fastq_unit'
        envmodules:
            config['tools']['trimmomatic']['modname']
        container:
            config['images']['wes_base']
        threads: 24
        shell: """
        myoutdir="$(dirname {output.one})"
        if [ ! -d "$myoutdir" ]; then mkdir -p "$myoutdir"; fi
        trimmomatic PE \\
            -threads {threads} \\
            -phred33 \\
            {input.r1} {input.r2} \\
            {output.one} {output.two} \\
            {output.three} {output.four} \\
            ILLUMINACLIP:{params.adapterfile}:3:30:10 \\
            LEADING:10 \\
            TRAILING:10 \\
            SLIDINGWINDOW:4:20 \\
            MINLEN:20
        """


    rule bwa_mem_fastq_unit:
        """
        Align one trimmed FASTQ unit with its lane/library-specific read group.
        """
        input:
            r1 = os.path.join(output_fqdir, "fastq_units", "{samples}", "{units}.R1.trimmed.fastq.gz"),
            r2 = os.path.join(output_fqdir, "fastq_units", "{samples}", "{units}.R2.trimmed.fastq.gz")
        output:
            temp(os.path.join(output_bamdir, "preprocessing", "fastq_units", "{samples}", "{units}.raw_map.bam"))
        params:
            genome = config['references']['BWAGENOME'],
            read_group = lambda w: read_group_for_unit(FASTQ_UNITS, w.samples, w.units),
            ver_samtools = config['tools']['samtools']['version'],
            ver_bwa = config['tools']['bwa']['version'],
            rname = 'bwamem_fastq_unit'
        envmodules:
            config['tools']['samtools']['modname'],
            config['tools']['bwa']['modname']
        container:
            config['images']['wes_base']
        threads: 24
        shell: """
        myoutdir="$(dirname {output})"
        if [ ! -d "$myoutdir" ]; then mkdir -p "$myoutdir"; fi
        bwa mem -M \\
            -R '{params.read_group}' \\
            -t {threads} \\
            {params.genome} \\
            {input.r1} {input.r2} | \\
        samtools sort -@12 -m 4G - -o {output}
        """


    rule markduplicates_fastq_units:
        """
        Merge all units for one biological sample and mark duplicates once per sample.
        """
        input:
            bams = lambda w: fastq_unit_bams(FASTQ_UNITS, w.samples, output_bamdir)
        output:
            bam = raw_map_bam,
            metrics = os.path.join(output_qcdir, "MarkDuplicates", "{samples}.markduplicates_metrics.txt")
        params:
            inputs = lambda w, input: " ".join(["--INPUT {}".format(bam) for bam in input.bams]),
            set_tmp = lambda w: set_tmp(),
            ver_gatk = config['tools']['gatk4']['version'],
            rname = 'markduplicates_fastq_units'
        envmodules:
            config['tools']['gatk4']['modname']
        container:
            config['images']['wes_base']
        shell: """
        {params.set_tmp}
        mkdir -p "$(dirname {output.bam})" "$(dirname {output.metrics})"
        gatk --java-options '-Xmx48g' MarkDuplicates \\
            {params.inputs} \\
            --OUTPUT {output.bam} \\
            --METRICS_FILE {output.metrics} \\
            --TMP_DIR ${{tmp}}
        """



localrules: raw_index
rule raw_index:
    """
    Make index of mapped BAM file.
    Honestly, it makes more sense to bundle this with the map step in most cases.
    The reason to keep it separate is if you want to allow custom mapped files (before
    recalibration) to be input into the pipeline. But we're not doing that here.
    @Input:
        One pair of FASTQ files (scatter)
    @Output:
        Aligned reads in BAM format
    """
    input:
        bam = raw_map_bam
    output:
        bai = temp(raw_map_bai),
    params:
        ver_samtools = config['tools']['samtools']['version'],
        rname = 'raw_index'
    envmodules:
        config['tools']['samtools']['modname']
    container:
        config['images']['wes_base']
    shell: """
    samtools index -@ 2 {input.bam} {output.bai}
    """


rule gatk_recal:
    """
    Base quality recalibration (BQSR), part of the GATK Best Practices.
    The idea is that each sequencer/run will have systematic biases.
    BQSR learns about these biases using known sites of variation (common SNPs),
    and uses it to adjust base quality on all sites, including novel sites of
    variation.  Since base quality is taken into account during variant calling,
    this will help pick up real variants in low depth or otherwise noisy loci.
    @Input:
        Aligned reads in BAM format (scatter)
    @Output:
        Aligned reads in BAM format, with altered quality scores
    """
    input:
        bam = raw_map_bam,
        bai = raw_map_bai,
    output:
        bam = os.path.join(input_bamdir, "{samples}.input.bam"),
        re = temp(os.path.join(output_bamdir, "preprocessing", "{samples}_recal_data.grp"))
    params:
        genome = config['references']['GENOME'],
        knowns = config['references']['KNOWNRECAL'],
        ver_gatk = config['tools']['gatk4']['version'],
        chrom = chroms,
        intervals = intervals_file,
        rname = 'recal'
    envmodules:
        config['tools']['gatk4']['modname']
    container:
        config['images']['wes_base']
    threads: 24
    shell: """
    mkdir -p "$(dirname {output.bam})"

    gatk --java-options '-Xmx48g' BaseRecalibrator \\
        --input {input.bam} \\
        --reference {params.genome} \\
        {params.knowns} \\
        --output {output.re} \\
        --intervals {params.intervals}

    gatk --java-options '-Xmx48g' ApplyBQSR \\
        --reference {params.genome} \\
        --input {input.bam} \\
        --bqsr-recal-file {output.re} \\
        --output {output.bam} \\
        --use-jdk-inflater \\
        --use-jdk-deflater
    """


rule bam_check:
    """
    This is a checkpoint to make sure BAMs are ready for variant calling.
    The read group (RG) tags are checked to make sure they match the sample ID
    inferred from the file name, and the bam is indexed. This rule needs to be
    refactored at some point. It is not making great use of snake-thonic.
    @Input:
        Aligned reads in BAM format (scatter)
    @Output:
        Aligned reads in BAM format, with appropriate RG tags and index file
    """
    input:
        bam = os.path.join(input_bamdir, "{samples}.input.bam")
    output:
        bam = os.path.join(output_bamdir, "final_bams", "{samples}.bam"),
        bai = os.path.join(output_bamdir, "final_bams", "{samples}.bai"),
        bai2 = os.path.join(output_bamdir, "final_bams", "{samples}.bam.bai"),
    params:
        ver_samtools = config['tools']['samtools']['version'],
        ver_gatk = config['tools']['gatk4']['version'],
        rname = 'bam_check',
        preserve_rg = 'true' if FASTQ_UNITS else 'false'
    envmodules:
        config['tools']['samtools']['modname'],
        config['tools']['gatk4']['modname']
    container:
        config['images']['wes_base']
    shell: """
    mkdir -p "$(dirname {output.bam})"

    if [[ "{params.preserve_rg}" == "true" ]]; then
        cp {input.bam} {output.bam}
    else
        sample={wildcards.samples}
        ID=$sample
        PL="ILLUMINA"  # exposed as a config param
        LB="na"        # exposed as a config param

        # Check if there is no header or any of the info
        HEADER=`samtools view -H {input.bam} | grep ^@RG`
        if [[ "$HEADER" != "" ]]; then
            t=(${{HEADER//\t/ }})
            echo ${{t[1]}}
            ID=`printf '%s\n' "${{t[@]}}" | grep -P '^ID' | cut -d":" -f2` #(${{t[1]//:/ }})
            PL=`printf '%s\n' "${{t[@]}}" | grep -P '^PL' | cut -d":" -f2` #(${{t[3]//:/ }})
            LB=`printf '%s\n' "${{t[@]}}" | grep -P '^LB' | cut -d":" -f2` #(${{t[2]//:/ }})
            if [[ "$ID" == "$sample" ]]; then
                echo "The header of the BAM file is correct"
            else
                ID=$sample
            fi
        fi

        gatk AddOrReplaceReadGroups \\
            --INPUT {input.bam} \\
            --OUTPUT {output.bam} \\
            --RGID ${{ID}} \\
            --RGLB ${{LB}} \\
            --RGPL ${{PL}} \\
            --RGSM ${{ID}} \\
            --RGPU na
    fi

    samtools index -@ 2 {output.bam} {output.bai}
    cp {output.bai} {output.bai2}
    """
