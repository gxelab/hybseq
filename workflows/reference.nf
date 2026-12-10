// Reference graph construction and indexing, shared by the DNA-seq and RNA-seq workflows.
include { CACTUS_PANGENOME } from '../modules/local/reference/cactus_pangenome'

workflow REFERENCE {
    take:
    assemblies               // path: Minigraph-Cactus seqfile

    main:
    ch_cactus = CACTUS_PANGENOME(assemblies)

    emit:
    gbz      = ch_cactus.gbz
    dist     = ch_cactus.dist
    min      = ch_cactus.min
    zipcodes = ch_cactus.zipcodes
    snarls   = ch_cactus.snarls
}
