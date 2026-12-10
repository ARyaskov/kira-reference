nextflow.enable.dsl = 2

process BUILD_REFERENCE {
    input:
    tuple val(assembly), path(annotation, name: 'annotation.gff3.gz'), path(fasta, name: 'genome.fa')

    output:
    path "reference.kref", emit: reference

    script:
    assert assembly ==~ /[A-Za-z0-9_.-]+/
    """
    kira-reference build --annotation annotation.gff3.gz --fasta genome.fa --assembly '${assembly}' --out reference.kref
    kira-reference verify reference.kref --mmap-immutable
    """
}
