process RUN_HMMER {
    label     'mem_min'
    label     'time_medium'
    label     'dynamic'
    container 'interpro/hmmer:3.3-1'

    input:
    tuple val(meta), path(fasta)
    path hmm
    val options    // e.g. "-Z 65245 -E 0.001"

    output:
    tuple val(meta), path("hmmsearch.out"), emit: results
    tuple val(task.process), val('hmmer'), eval("software-version '^# HMMER ([^ ]+).*' hmmsearch -h"), topic: versions

    script:
    """
    hmmsearch \
        ${options} \
        --cpu ${task.cpus} \
        ${hmm} ${fasta} > hmmsearch.out
    """
}
