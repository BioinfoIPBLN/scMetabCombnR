# Bundled gene sets

`bundled_gene_sets()` lists them with their keywords.
`data-raw/build_gene_sets.R` in the source of the package builds the second
and the third file from the downloads of the two projects.

## REACTOME_metabolism.gmt

82 metabolic pathways of Reactome, as distributed with scMetabolism
(<https://github.com/wu-yc/scMetabolism>). Keyword `"REACTOME"`.

## Reactome_v98_metabolism.gmt

The 325 human pathways below "Metabolism" (R-HSA-1430728) in Reactome
release 98 that have genes, at every level of the hierarchy, from
`ReactomePathways.gmt` and `ReactomePathwaysRelation.txt`
(<https://reactome.org/download-data>). The second column is the stable
identifier of the pathway. Keyword `"REACTOME_METABOLISM"`.

Reactome releases its data under the Creative Commons Public Domain
Dedication (CC0), <https://reactome.org/license>.

## Human-GEM_v2.1.1_subsystems.gmt

The 138 subsystems of Human-GEM 2.1.1 that have genes
(<https://github.com/SysBioChalmers/Human-GEM>, Robinson et al. 2020,
Sci Signal 13:eaaz1482). The genes of a subsystem are those of the
gene-reaction rules of its reactions, as gene symbols. Subsystems are not
exclusive: "Transport reactions", "Isolated" and "Miscellaneous" are kept as
they are in the model. Keyword `"HUMAN_GEM"`.

Human-GEM is released under the Creative Commons Attribution 4.0
International licence (CC BY 4.0). The file is derived from
`model/Human-GEM.yml` and `model/genes.tsv` of that release.

## KEGG

The KEGG gene sets of scMetabolism and of the pipeline of Xiao, Dai and
Locasale were part of this package up to version 0.2.1. KEGG is an original
database product, copyright Kanehisa Laboratories
(<https://www.kegg.jp/kegg/legal.html>), and grants no general permission to
redistribute its data, so the file was removed. `msigdb_gmt("C2",
"CP:KEGG_LEGACY")` writes the KEGG gene sets of MSigDB to a GMT file, under
the terms of MSigDB.
