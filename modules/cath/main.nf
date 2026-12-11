process SEARCH_GENE3D {
    label     'mem_min'
    label     'time_short'
    label     'dynamic'
    container 'interpro/cath:0.16.10'

    input:
    tuple val(meta), val(meta2), path(fasta)
    tuple path(hmmfile), path(dom2fam), path(disc_pickle)

    output:
    tuple val(meta), val(meta2), path("hmmsearch.out"), path("cath.tsv"), emit: results
    tuple val(task.process), val('hmmer'), eval("software-version '^# HMMER ([^ ]+).*' hmmsearch -h"), topic: versions
    tuple val(task.process), val('cath-resolve-hits'), eval("software-version '.*v([0-9][^ ]*).*' cath-resolve-hits --version"), topic: versions
    tuple val(task.process), val('assign_cath_superfamilies.py'), val('4.3.0'), topic: versions

    script:
    """
    hmmsearch \
        -Z 65245 -E 0.001 \
        --cpu ${task.cpus} \
        ${hmmfile} ${fasta} > hmmsearch.out

    cath-resolve-hits \
        --input-format=hmmsearch_out \
        --min-dc-hmm-coverage=80 \
        --worst-permissible-bitscore=25 \
        --output-hmmer-aln hmmsearch.out > resolved.out

    assign_cath_superfamilies.py \
        ${dom2fam} \
        ${disc_pickle} \
        resolved.out \
        cath.tsv
    """
}

process PARSE_CATHGENE3D {
    label    'mem_low'
    label    'time_short'
    executor 'local'

    input:
    tuple val(meta), val(meta2), val(hmmseach_out), val(cath_tsv)

    output:
    tuple val(meta), val(meta2), path("cathgene3d.json")

    exec:
    def member_db = "CATH-Gene3D"
    def hmmer_matches = uk.ac.ebi.interpro.HMMER3.parseOutput(hmmseach_out, member_db)
    def cath_domains = uk.ac.ebi.interpro.CATH.parseAssignedFile(cath_tsv)
    def matches = uk.ac.ebi.interpro.CATH.mergeWithHmmerMatches(cath_domains, hmmer_matches, member_db)
    def filepath = task.workDir.resolve("cathgene3d.json")
    filepath.text = groovy.json.JsonOutput.toJson(matches)
}

process SEARCH_FUNFAM {
    label     'mem_min'
    label     'time_medium'
    label     'dynamic'
    container 'interpro/cath:0.16.10'

    input:
    tuple val(meta), val(meta2), path(fasta), path(cathgene3d_json)
    path root_dir

    output:
    tuple val(meta), val(meta2), path("hmmsearch.out"), path("resolved.out"), emit: results
    tuple val(task.process), val('hmmer'), eval("software-version '^# HMMER ([^ ]+).*' hmmsearch -h"), topic: versions
    tuple val(task.process), val('cath-resolve-hits'), eval("software-version '.*v([0-9][^ ]*).*' cath-resolve-hits --version"), topic: versions
    tuple val(task.process), val('pre-funfam.py'), val('52795ae6dd7297fad9a4ed168a85e5201e8de9bd'), topic: versions

    script:
    """
    pre-funfam.py -t ${task.cpus} ${fasta} ${cathgene3d_json} ${root_dir} > hmmsearch.sh

    bash hmmsearch.sh > hmmsearch.out

    cath-resolve-hits \
        --input-format=hmmsearch_out \
        --min-dc-hmm-coverage=80 \
        --worst-permissible-bitscore=25 \
        --output-hmmer-aln hmmsearch.out > resolved.out
    """
}


process PARSE_FUNFAM {
    label    'mem_low'
    label    'time_veryshort'
    executor 'local'

    input:
    tuple val(meta), val(meta2), val(hmmseach_out), val(resolved_tsv)

    output:
    tuple val(meta), val(meta2), path("cathfunfam.json")

    exec:
    def member_db = "CATH-FunFam"
    def hmmer_matches = uk.ac.ebi.interpro.HMMER3.parseOutput(hmmseach_out, member_db)
    def funfam_domains = uk.ac.ebi.interpro.CATH.parseResolvedFile(resolved_tsv)
    def matches = uk.ac.ebi.interpro.CATH.mergeWithHmmerMatches(funfam_domains, hmmer_matches, member_db)
    def filepath = task.workDir.resolve("cathfunfam.json")
    filepath.text = groovy.json.JsonOutput.toJson(matches)
}
