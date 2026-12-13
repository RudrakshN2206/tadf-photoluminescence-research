# Literature evidence register

Update this register when a source is screened or read. Record the question it supports, the source locator, and any limitation on claims. The entries below are a starting set, not a systematic search. When the review begins, record databases, exact search strings, dates, inclusion criteria and reasons for excluding papers.

| Source | Role and evidence | Status |
| --- | --- | --- |
| [Huang and Cole 2026](https://doi.org/10.1021/acs.jcim.6c00425) | Direct benchmark. Solution PL prediction, dataset size, author split strategy and model comparison. Methods and Results, especially paper pp. 5758–5760. Use its performance only with its evaluation protocol. | Read for pilot and audit |
| [Huang and Cole methods supplement](https://doi.org/10.1021/acs.jcim.6c00425.s001) | Section S1 and Table S1 describe extraction, error categories and author ground-truth designation. Figshare metadata is stored beside the PDF. | S1 reviewed |
| [Huang and Cole data supplement](https://doi.org/10.1021/acs.jcim.6c00425.s002) | Paper-aligned CSVs, source DOIs and annotated workbook. Supplements have a separate license from the article. | CSVs audited |
| [Uoyama et al. 2012](https://doi.org/10.1038/nature11687) | Experimental TADF and OLED motivation. A device paper with a different endpoint from solution PL prediction. | Cited in pilot review |
| [Wu et al. 2018](https://doi.org/10.1039/C7SC02664A) | Molecular benchmarking and scaffold-based validation. | Cited in pilot review |
| [Barber et al. 2023](https://arxiv.org/abs/2202.13415) | Conformal prediction under departures from exchangeability. Relevant to evaluating interval coverage under a chemical distribution shift. | Cited in pilot review |
| [Li et al. 2023](https://doi.org/10.1039/D2TC04403J) | Candidate primary source for repeat review, IDs 470 and 471. | Workbook Table 1 footnotes reviewed, independent table access pending |
| [Zheng et al., NA-TNA paper](https://doi.org/10.1039/C5TC00779H) | Table 1 distinguishes 540 nm toluene from 605 nm ethyl acetate for NA-TNA. Supports collapse of redundant final label ID 613. | Original table checked |
| [Kumar et al., phosphine chalcogenide donor study](https://doi.org/10.1039/D1TC05696D) | Table 2 and reference 86 distinguish the paper's 476 nm 2CzPN value and the cited 484 nm value. | Original table checked |
| [Wong et al. 2018](https://doi.org/10.1021/acsami.8b11136) | Table 3 is the original source of 484 nm 2CzPN emission in toluene. Provides the measurement DOI for ID 380. | Original table checked |
| [Si et al. 2023](https://doi.org/10.1039/D3TC02352D) | Table 1 and Figure 3 support 595 nm DMACBP emission in toluene for record 493. | Original table checked |
| [Angelopoulos and Bates](https://arxiv.org/abs/2107.07511) | Split-conformal prediction and the finite-sample residual rank rule used in protocol 005. | Used for interval protocol |
| [Lei et al.](https://arxiv.org/abs/1604.04173) | Locally adaptive split-conformal regression motivated the scaled residual construction. Protocol 006 defines its own fixed, fingerprint-based local scale. | Used for the adaptive interval protocol |
| [RDKit Morgan bit explanations](https://www.rdkit.org/docs/GettingStartedInPython.html#explaining-bits-from-fingerprints) | Atom/radius environment mapping used to visualize folded bits in protocol 007. | Read for bit mapping |
| [Ha et al. 2024](https://doi.org/10.1016/j.synthmet.2024.117551) | Abstract and introduction distinguish 4DBF-oBNPhCz and two other host molecules from the TADF dopant TtBCz-Trz. Used for the compound-role evidence register. | Role checked in primary source |
| [Crossref REST API](https://www.crossref.org/documentation/retrieve-metadata/rest-api/) | Reproducible metadata screening for the 182 development measurement DOIs. The dated project snapshot contains titles and keyword cues. | Used for role screen 008 |
| [SiCT host study](https://doi.org/10.1016/j.dyepig.2019.04.014) | Primary abstract identifies SiCT as the bipolar host. | Compound role checked |
| [Liu et al. 2017](https://doi.org/10.1002/adom.201700145) | Primary abstract describes NZ2AC as an HLCT fluorescent emitter and specifies the proposed triplet channel. | Compound role checked |

The [priority source review](../data/curation/flagged_source_review_009.tsv) registers the sources and evidence limits for all 16 flagged records. It includes primary article abstracts, accepted article text and supplementary tables. The deposited [Silva et al. paper](https://zenodo.org/records/10868735) was checked against Zenodo's file checksum `637b22f0c9663eb74082087b805c147d` (MD5). The role comes from Table 4 and Fig. 6. The room-temperature toluene label comes from Table 3 and Fig. 4a.

[Source review 010](../data/curation/fold_source_review_010.tsv) adds source locators for the priority follow-up. The downloaded original supplements have the following SHA-256 fingerprints.

| Source | Evidence checked | SHA-256 |
| --- | --- | --- |
| [Kang et al., oCzTrz supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0143720823001754-mmc1.docx) | Fig. S1a and Experimental section | `3a15187a4f275a78e4b000fb65a9f5c056748635355283caf63b31dc515b2f71` |
| [Kang et al., tPDBA supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0143720824001839-mmc1.docx) | Fig. S17 | `3209c8820dff36a5ac23b7c60682e10207ff411b86c5e7b7715daaf44d6c85e8` |
| [Cai et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S138589472033713X-mmc1.pdf) | Figs. S5 and S6 | `cf88f84a6da4dbd9d2dafe34dcaff0eb2fceb92981ebe22c7d75aa4ab6700e8f` |
| [Zhang et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0143720822005563-mmc1.docx) | Figs. S1, S6 and S9 | `b01dc026987231300dd32f8f3d8bf3c849cbc24d0e09218926134ffe4a8d5b33` |
| [Tian et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S138589472401177X-mmc1.docx) | Scheme S1, Figs. S6 and S9 | `ac1ba0790b6105bb8f92abf03069eab4dadb1db021f8bb9c96ee7cbdcfad77f0` |

[Emitter measurement review 012](../data/curation/emitter_measurement_review_012.tsv) links all 28 measurement checks to the primary publication or its supplement. For the DI-PF and DI-PI entries, Fig. 2 and the absorption and emission section identify the solvents. The correction republishes the wavelength values while updating the singlet and triplet energy entries. The Hong et al. solution transient discussion cites Fig. S19, and Fig. 6 concerns doped films. [Sharma and Sengupta article text](https://www.researchgate.net/publication/374968248_Twisted_organic_TADF_triads_based_on_a_diindolocarbazole_donor_for_efficient_photoisomerization_of_stilbene_and_photo-arylation_of_heteroarenes) · [Publisher correction](https://doi.org/10.1039/D5QO90048D) · [Hong et al. repository PDF](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/24529/Hong_2021_JMCC_Fluorinated_CC.pdf?sequence=1)

| Downloaded source | Evidence checked | SHA-256 |
| --- | --- | --- |
| [Maeng et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0143720821004460-mmc1.docx) | Figs. S5b–d, S7b–d and S8 | `88779a7770f7f20f75575819b88febf1bbe554f3e32317f375554158793dd9e9` |
| [Hong et al. repository PDF](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/24529/Hong_2021_JMCC_Fluorinated_CC.pdf?sequence=1) | Table 2, Fig. 5, Fig. 6 and the solution and film photophysics discussion | `4e4001faec0e01789ecd8ff70c31f6aa30d03395d15196c923f551d0843869bd` |

[Emitter measurement review 013](../data/curation/emitter_measurement_review_013.tsv) records exact, approximate and pending checks from combined folds 1 and 4. Liu et al. Table 1 footnote b assigns 456 nm to the 4TCzBN parent in toluene. The primary table for the DCBTRZ and PPCTRZ temperature flags remains open. [Liu et al. accepted manuscript](https://www.lookchem.com/FreePDFArticle_19264-74-5_82632146.htm) · [Wang et al. article](https://pubs.rsc.org/en/content/articlelanding/2023/nj/d2nj04063h)

| Supplement | Evidence checked | SHA-256 |
| --- | --- | --- |
| [Ha et al.](https://ars.els-cdn.com/content/image/1-s2.0-S0379677924000134-mmc1.docx) | Table S2, exact toluene peak and delayed component | `03d70be753db195a5f7133ea9cc7b6639edbf1bb5b3842cca6f42fe574138b72` |
| [Tian et al.](https://ars.els-cdn.com/content/image/1-s2.0-S138589472401177X-mmc1.docx) | Figs. S5a and S6c, concentration-dependent DPTZ-TP bands | `ac1ba0790b6105bb8f92abf03069eab4dadb1db021f8bb9c96ee7cbdcfad77f0` |
| [Chen et al.](https://ars.els-cdn.com/content/image/1-s2.0-S1385894721046544-mmc1.docx) | Figs. S1b and S2, other solvents and doped films for F2AcBO | `ad2a58b1afb94cb2ef7d6382c0024be58640ae432ac2664211d53f1fc12023ec` |
| [Lv et al.](https://ars.els-cdn.com/content/image/1-s2.0-S1385894720323019-mmc1.docx) | Figs. S3 and S4, checks for the reported SF23oTz bands | `ac02c027ec560b81b6e6c9d54f105b3fdc6e20824d60d78b9d520fa69a76590f` |
