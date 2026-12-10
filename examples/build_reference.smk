rule build_reference:
    input:
        annotation="resources/annotation.gff3.gz",
        fasta="resources/genome.fa",
    output:
        "results/reference.kref",
    params:
        assembly="example-assembly",
    shell:
        """
        kira-reference build --annotation {input.annotation:q} --fasta {input.fasta:q} --assembly {params.assembly:q} --out {output:q}
        kira-reference verify {output:q} --mmap-immutable
        """
