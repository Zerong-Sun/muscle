# Existing enzyme sequence source review

This review uses the `local-v0.6.2-affitin` snapshot. Joining `observations.csv` with `constructs.csv` on `construct_id` covered 3,942 observations. The stored grades comprise 74 `verified_complete`, 155 `verified_reconstructed`, 686 `reference_only`, and 3,027 `unknown` observations. The following source checks identify gaps between published reference material and the exact protein used for an existing assay. The snapshot contains the observation IDs for each source and construct below.

## Large sequence gaps

| Snapshot source | Affected observations | Source finding |
| --- | ---: | --- |
| `US20210130743A1` | 2,216 across 2,211 constructs | Example 3, Table 2 uses variant names. The reviewed records have no assay-specific full-chain evidence linked to those names. [Patent](https://patents.google.com/patent/US20210130743A1/en) |
| `ephod_zenodo_14252615` | 370 | The supplementary collection links enzyme accessions to catalytic pH optima. The local rows preserve those accessions as reference chains. Confirmation of each assayed form requires its original publication and sample-specific evidence. [EpHod source](https://zenodo.org/records/14252615) |
| `10.3390/foods12040879` | 49 across seven constructs | Methods §2.1 names AFW21197.1 as the source xylanase sequence. Methods §2.2–2.3 describe the pET28a construct, affinity purification and gel purity. Supplementary Figs. S1–S2 document the same-construct untreated baseline. The complete terminal identities of the assay preparations remain unconfirmed. [Foods article](https://www.mdpi.com/2304-8158/12/4/879) |

## Preparation-level cross-checks

| Construct and current grade | Affected observations | Evidence needed for a full-chain assignment |
| --- | ---: | --- |
| Soybean GmMAN19-1, `ct-8f747e918507444a8bf3d7f4`, `reference_only` | 9 | The two crystallographic deposits share a sequence beginning with GSPEF followed by residues 29–410 of I1NBK5. The article describes Cys28 as the mature start, with Gly-Ser left by tag cleavage. The product mass spectra concern carbohydrates. A preparation-specific terminal sequence or clarification of which deposited construct supplied the biochemical assay is needed. [Primary article](https://doi.org/10.1021/acs.jafc.5c03141) · [9M20](https://www.rcsb.org/structure/9M20) · [9M21](https://www.rcsb.org/structure/9M21) |
| LipB WT, `ct-5f999e623534ab49e90c0811`, `reference_only` | 3 | Eggert et al. identify the start of secreted LipB from *B. subtilis* TEB1003 by Edman sequencing. Their comparison uses a separately expressed *E. coli* WT preparation and does not identify which WT preparation produced the Fig. 3B curve. The WT preparation identity and, if recombinant, its terminal processing remain unresolved. [Primary article](https://doi.org/10.1046/j.1432-1327.2000.01736.x) |
| LipB A76G, `ct-60750792955b6696aea7cc21`, `reference_only` | 3 | The variant was tested as a recombinant preparation. The native WT Edman result does not establish its secretion junction or terminal processing. [Primary article](https://doi.org/10.1046/j.1432-1327.2000.01736.x) |
| ManB DSM13, `ct-bd3ae543a9845b1f485bd042`, `reference_only` | 12 | Fig. 4 uses the 2010 periplasmic preparation. The paper's XhoI N-terminal cloning junction differs from the BglII junction of the 2011 crystallization preparation. The 2011 intact mass supports that preparation. A terminal sequence or intact-mass match from the 2010 assay preparation is still missing. [Assay study](https://doi.org/10.1186/1475-2859-9-20) · [Crystallization study](https://doi.org/10.1107/S1744309110049067) |
| CtCel6A catalytic domains, `ct-6ee79632cf96248e2b2304ef`, `ct-fa5dd43ccd8b4f406710bd94`, `ct-0f7b463dd94aa34a1529c536`, `ct-9dd0324b85d5d091c6e89741`, `reference_only` | 12 | The catalytic-domain deposit linked to the paper is a partial CDS translation. Published construct information does not resolve the complete expressed termini. The 12 separate full-length observations already have the `verified_reconstructed` grade. [Primary article](https://doi.org/10.1007/s13205-022-03339-4) |
| CelA203, `ct-4c71f1bd62a3e35695f92ca4`, `reference_only` | 7 | QRY06288.1 is the natural source protein. Figure 3B uses the pET29a expression preparation. The paper's apparent molecular mass does not establish signal-segment processing or the final terminal sequence. [Primary article](https://doi.org/10.4014/jmb.2111.11017) |
| LpLacLM, `ct-81cf0f4230360abe6332fe70`, `reference_only` | 6 | TPV65575.1 and TPV65574.1 identify the natural subunits. The study characterized a recombinant heterodimer. The full tag and junction sequence of both assay chains remains unconfirmed. [Primary article](https://doi.org/10.1016/j.lwt.2024.117234) |
| GFPcon and GFP14R, `ct-445924eab26eba178d155de0`, `ct-b1c68bd6c2acddf34faf2538`, `reference_only` | 2 | Figure 5B used synthesized constructs with reported C-terminal His tags. The two structures cited for interpretation were modeled from 1GFL. Article and supplement do not give the actual full tagged insert or terminal protein analysis. [Primary article](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0040410) |
| PelN, `ct-eec08ca1aa971ed574b83117`, `unknown` | 2 | The paper identifies *Paenibacillus* sp. 0602 at the genus and strain-label level. Source organism scope and the exact assayed form require confirmation. [Primary article](https://doi.org/10.1186/1472-6750-14-18) |
| r-PL-STR, `ct-9fb5caf00cf037c7a1c95152`, `unknown` | 1 | The paper identifies *Streptomyces* sp. S27 at the genus and strain-label level. Source organism scope and the exact assayed form require confirmation. [Primary article](https://doi.org/10.1007/s10295-012-1085-1) |

## Observation IDs for direct preparation comparisons

- **GmMAN19-1** `ob-1d86381b8bbfa7c515142d4d`, `ob-3db593a97b33cbc1622c3392`, `ob-9f875f80bbf1d292b13ef470`, `ob-b74563f765d752600633964f`, `ob-ba5457ac58e2e9ea5e04cb62`, `ob-babcfe80b8257b6d1d3c25a4`, `ob-d201160f38b62e49b4c3413c`, `ob-e958491e6b0b79c454ae0259`, `ob-ed98ef3e5ef0773943a34ba6`.
- **LipB WT** `ob-6c3fd1d5ebc784044ee883e9`, `ob-b27f5814b66e54db7835d1b1`, `ob-cb008aa5dd056625729f9976`.
- **LipB A76G** `ob-119e88a07b1bdffda5262e78`, `ob-2d9d8e23e75120f85de55a7c`, `ob-3654d637373f146f43d34756`.
- **ManB DSM13** `ob-22362308e861019aa3345f93`, `ob-537b4de87cbf2d4a08c45a57`, `ob-5432dc8556d905eab954e60d`, `ob-6fe6c152fde5d66e5f4fa122`, `ob-73b5f9ac883eb10739a9ec20`, `ob-8c7b6827b296b0737732bc28`, `ob-918a6bb5acf576e92849a5fe`, `ob-99fbea88a938cac4e7aa0060`, `ob-c01a04aad1964fc9253230ef`, `ob-ca066b1f9b1480c2021d6033`, `ob-d17cc5bc5d535d64e9466f1f`, `ob-dbaa74ca367dfd9d42b1da08`.
- **GFP** `ob-8390a7c9c307a0f185c63412`, `ob-ff7deed51bbecda0c08a7f7a`.
- **PelN** `ob-683c2bc43e97dc92aa0a5b27`, `ob-eb22f6d3fa344910752279d6`.
- **r-PL-STR** `ob-03a5fbbeb92ff67f46f51d8f`.
