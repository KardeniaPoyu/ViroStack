# References and source attribution

Scientific tool references are distinct from workflow software versions, database releases and the user's experimental literature. User study papers and unpublished materials do not belong in this generic repository.

[Bibliographic records](references.bib) provide a starting set of method citations, checked against the primary publication pages. Use the official tool pages below to retrieve citations for additional selected tools.

| Capability | Primary source |
|---|---|
| Workflow engine | [Snakemake documentation](https://snakemake.readthedocs.io/en/stable/) |
| Viral quality | [CheckV](https://bitbucket.org/berkeleylab/checkv/src/master/) |
| Viral discovery | [VirSorter2](https://github.com/jiarong/VirSorter2), [VIBRANT](https://github.com/AnantharamanLab/VIBRANT), [DeepVirFinder](https://github.com/jessieren/DeepVirFinder) (method; the workflow runs the [PyTorch protocol](https://github.com/secdio/DeepVirFinder_protocol), Current Protocols 2026, doi:10.1002/cpz1.70310) |
| Viral classification | [geNomad](https://github.com/apcamargo/genomad), [PhaBOX](https://github.com/KennthShang/PhaBOX) |
| Function and context | [DRAM](https://github.com/WrightonLabCSU/DRAM), [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) |
| Host prediction | [iPHoP](https://bitbucket.org/srouxjgi/iphop/src/main/) |
| Genome quality/taxonomy | [CheckM2](https://github.com/chklovski/CheckM2), [GUNC](https://github.com/grp-bork/gunc), [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) |
| Abundance | [CoverM](https://github.com/wwood/CoverM) |
| Microbial profiles | [Kraken2](https://github.com/DerrickWood/kraken2), [MetaPhlAn](https://github.com/biobakery/MetaPhlAn), [HUMAnN](https://github.com/biobakery/humann) |
| Defense systems | [DefenseFinder](https://github.com/mdmparis/defense-finder) |
| Microdiversity | [inStrain](https://github.com/MrOlm/inStrain) |

The exact software/database versions used for a result are in that run's provenance, not inferred from the newest upstream documentation. Cite the original tools and resources actually used, as well as the workflow once its release citation is established.

Database acquisition URLs and access restrictions have one maintained home in [the resource registry](../../resources/databases/registry.yaml). Before including upstream source, models or examples, record the source revision and redistribution terms.
