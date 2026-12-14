# Data sources and terms

The distributed example consists entirely of independently simulated records. No third-party cohort tables, patient identifiers, real pair-level results, or research-derived figures are distributed in this repository.

## External cohort sources

OncoContext supports processed inputs originating from cBioPortal DataHub. Source study citations and access links:

- TCGA PanCancer Atlas breast carcinoma: https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018
- METABRIC: Curtis et al., Nature 2012, https://doi.org/10.1038/nature10983; Pereira et al., Nature Communications 2016, https://doi.org/10.1038/ncomms11479. https://www.cbioportal.org/study/summary?id=brca_metabric
- MSK breast cancer: Razavi et al., Cancer Cell 2018, https://doi.org/10.1016/j.ccell.2018.08.008. https://www.cbioportal.org/study/summary?id=breast_msk_2018
- cBioPortal: Cerami et al., Cancer Discovery 2012, https://doi.org/10.1158/2159-8290.CD-12-0095; Gao et al., Science Signaling 2013, https://doi.org/10.1126/scisignal.2004088.

## Source licences

- [METABRIC study terms](https://github.com/cBioPortal/datahub/blob/master/public/brca_metabric/LICENSE) and [MSK study terms](https://github.com/cBioPortal/datahub/blob/master/public/breast_msk_2018/LICENSE): [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). Public use of applicable derived databases or produced works requires attribution and the access and share-alike conditions of the licence, including section 4.6.
- [TCGA study terms](https://github.com/cBioPortal/datahub/blob/master/public/brca_tcga_pan_can_atlas_2018/LICENSE): Broad Institute GDAC TCGA Analysis Pipeline terms.
- [DataHub repository](https://github.com/cBioPortal/datahub#license).

The MIT software licence does not grant rights to these data. The exact historical processed input snapshot is not distributed here. Its recorded fingerprints appear in `provenance.json`; the upstream archives were not independently rehashed. The original raw-to-processed workflow is not included. External inputs must be obtained and used under their applicable source terms.
