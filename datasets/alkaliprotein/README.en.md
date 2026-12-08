# Alkaliprotein

Alkaliprotein collects experimental observations of protein integrity and function under or after alkaline exposure. Version 0.6.2 contains **3,522 observations from 56 source records across 43 tasks**. One row represents an observation, so a construct may appear under multiple conditions or endpoints.

| Data | Coverage |
| --- | --- |
| Sequences | 511 chain records, with sequence links for 683 observations. Of these, 59 direct observations are associated with complete assayed-chain candidates. |
| Structures | Five experimental structure files, with chain mappings and residue-level features in the report archive. |
| Measurements | Enzyme activity, binding and column capacity, physical changes such as aggregation, and chemical changes such as site-specific modifications. Points, intervals, censored values and qualitative observations are recorded separately. |
| Splits | All public observations are retrospective development data. There are currently zero prospective blind-test labels. |

## Sources and interpretation

- The [industrial mannanase patent](https://patents.google.com/patent/US20210130743A1/en) contributes 2,216 detergent-storage activity observations normalized to refrigerated controls. Many records lack a verified complete assayed chain.
- [Cytiva patent data](https://patents.google.com/patent/EP3455242B1/en) and [Pro-PRIME](https://doi.org/10.7554/eLife.102788) contribute affinity or column-capacity observations. Assay endpoints and normalization denominators are recorded separately.
- [CelA203](https://doi.org/10.4014/jmb.2111.11017) contributes seven figure-derived candidate observations. The assayed termini and normalization denominator remain unresolved.
- The upstream [EpHod archive](https://doi.org/10.5281/zenodo.14252615) contains 9,855 catalytic pH-optimum rows. This release includes 370 reviewed rows as a separate auxiliary task.

Source locators, evidence grades and source-specific reuse terms are recorded per observation. The dataset card does not grant a uniform license. Training comparisons should keep related constructs, studies and homologs together before augmentation. Representation masking is a training-only regularizer and adds no experimental observations.

[Observation table](observations.csv) · [Chain table](chains.csv) · [Source table](sources.csv) · [Release manifest](manifest.json) · [Audit archive](audit_bundle.zip) · [Structures and report assets](data_expansion_report_assets.zip)

---

## 中文数据卡
