process ESL_TRANSLATE {
    label     'mem_low'
    label     'time_short'
    container 'interpro/esl-translate:0.46'

    input:
    path fasta

    output:
    path "translated.fasta"

    script:
    """
    awk '/^>/ { h = 1 } h || !/^;/' "${fasta}" > "${fasta}.nocomments"
    esl-translate "${fasta}.nocomments" > translated.fasta
    """
}
