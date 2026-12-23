# Where each table and figure of the article comes from

This map follows the article prepared for *Perspectives in Ecology and Conservation* and its
supplementary material. The article numbers its tables and figures differently from the monograph, so
use this file with the article and `TABLE_MAP.md` with the monograph. The column "In the monograph"
gives the number of the same item there.

Paths are relative to `Outputs/Manuscrito/`, where the scripts write; the archived copies in this
repository are in the subfolders of `Outputs/` with the same names. Files without a subfolder are in
`Outputs/Part_III/`.

## Main text

| Item | In the monograph | Produced by | File |
|---|---|---|---|
| Table 1, a priori model | Table 3 | `03` | `Table_S_PartIII_ConfirmatoryModel.csv`; the sums of Akaike weights are in `Table_S_PartIII_VariableImportance.csv` |
| Table 1, permutation null | Table S14 | `05` | `PartV/TableS_PartV_NullSimulation.csv` |
| Table 1, reported model | Table 4 | `05` | `PartV/TableS_PartV_Uncoupled_Model.csv` |
| Fig. 1, composition ridgelines | Figure 2 | `01` | `PartI/Figure2_Ridgeline_Composition.tiff` |
| Fig. 2, genus-level effect heatmap | Figure 7 | `03` | `Figure_PIII_08_Effect_Heatmap.tiff` |
| Fig. 3, conservation value index | Figure 8 | ArcGIS Pro, outside the R chain | not in the repository; Section 3 of the supplementary material states the steps |
| Correlations of envelope area with forest area and with forest cover (Section 2.2), of envelope extent with shape complexity (Section 4.2) and with the number of records (Section 3.2) | Section 4.1 | outside the R chain | Pearson correlations on the 67 units, from `Dados/Processados/Data_Raw_WithCoords.csv` (repository root) and `PartVI/Records_Per_Unit.csv`; no script writes them |

## Supplementary material

| Item | In the monograph | Produced by | File |
|---|---|---|---|
| Table S1, algebraic coupling | Table S5 | `05` | `PartV/TableS_PartV_Identity_and_PartialCorrelations.csv` |
| Table S2, separability of forest configuration from amount | Table S20 | `05`, `03` | `PartV/TableS_PartV_Proximity_Amount_Correlations.csv`, `PartV/TableS_PartV_Proximity_Conditioned.csv`, `Table_S_PartIII_FRAC_Area_Correlation.csv` |
| Table S3, land cover classes | Table S1 | written by hand | no producing script |
| Table S4, landscape metrics | Table S2 | written by hand | no producing script |
| Table S5, dispersal distances and the search radius of the proximity index | Table S3 | computed by hand | `Dados/Processados/homerange_csv.CSV` (repository root), with d = 7 √A for each taxon |
| Table S6, robustness of the comparison among taxa | Table S10 | `01` | `PartI/TableS_Spatial_Residual_Correlogram.csv`, `PartI/TableS_Spatial_Species_Test.csv`, `PartI/TableS_Sensitivity_Composition_Tests.csv` |
| Table S7, variance inflation factors | Table S4 | `02` | `PartII/TableII_1_VIF_RDA.csv`, `PartII/TableII_1_VIF_VP.csv` |
| Table S8, choice of the response distribution | Table S7 | `03` | `Table_S_PartIII_ModelComparison.csv`, `Table_S_PartIII_Diagnostics.csv` |
| Table S9, a priori model and selection uncertainty | Table S15 | `03` | `Table_S_PartIII_ConfirmatoryModel.csv`, `Table_S_PartIII_VIF.csv`, `Table_S_PartIII_Dredge_FullTable.csv`, `Table_S_PartIII_Averaging_FullVsConditional.csv` |
| Table S10, composition by taxon | Table S8 | `01` | `PartI/Table3_Medians_Composition_PLAND.csv`, `PartI/Table3b_Medians_MinorClasses.csv`, `PartI/Table1_Composition_By_Species.csv`, `PartI/Table1b_MinorClasses_And_LPI_By_Species.csv` |
| Table S11, configuration of forest by taxon | Table S9 | `01` | `PartI/Table4_Medians_Configuration.csv`, `PartI/Table2_Configuration_By_Species.csv` |
| Table S12, PERMANOVA of composition among the nine taxa | Table 1 | `01` | `PartI/TableS4_PERMANOVA_Global.csv`, `PartI/TableS_Spatial_Species_Test.csv` |
| Table S13, comparison of composition between taxa | Table S12 | `01` | `PartI/TableS3_Betadisper.csv` (taxon rows), `PartI/TableS5_PERMANOVA_Pairwise_Species.csv` |
| Table S14, permutation tests of the RDA | Table S6 | `02` | `PartII/TableII_4b_RDA_Transformation_Comparison.csv`, `PartII/TableII_5_Response_Size_Dependence.csv`, `PartII/TableII_4_RDA_Anova_Terms_Sequential.csv`, `PartII/TableII_4e_RDA_Without_Patch_Density.csv` |
| Table S15, tests of each RDA term adjusted for all the others | Table 2 | `02` | `PartII/TableII_4_RDA_Anova_Marginal.csv` |
| Table S16, envfit | Table S11 | `01` | `PartI/TableS2_Envfit_Configuration.csv` |
| Table S17, variation partitioning | Table S13 | `02`, `06` | `PartII/TableII_2a_MEM_Global_Test.csv`, `PartII/TableII_2_MEMs_Selected.csv`, `PartII/TableII_6_MEM_Global_Tests.csv`, `PartII/TableII_6c_Moran_I_Residuals.csv`, `PartII/TableII_3c_VP_Fractions_Without_Ratio_Metrics.csv`, `PartII/TableII_3d_VP_Sensitivity_Summary.csv` |
| Table S18, permutation null | Table S14 | `05` | `PartV/TableS_PartV_NullSimulation.csv`, `PartV/TableS_PartV_AICc_Under_Null.csv` |
| Table S19, gain from the interaction | Table S16 | `05` | `PartV/TableS_PartV_Interaction_Gain.csv` |
| Table S20, reported model with its standard errors | Table 4 | `05` | `PartV/TableS_PartV_Uncoupled_Model.csv` |
| Table S21, sensitivity to spatial structure and to overlap | Table S17 | `03`, `06`, `05` | `Table_S_PartIII_SpatialSensitivity.csv`, `PartII/TableII_6b_Reported_Model_With_MEMs.csv`, `PartII/TableII_6c_Moran_I_Residuals.csv`, `PartII/TableII_6d_DHARMa_Reported_Model.csv`, `PartV/TableS_PartV_Spatial_Thinning.csv` |
| Table S22, six specifications | Table S18 | `05` | `PartV/TableS_PartV_Specifications.csv` |
| Table S23, number of records and envelope extent | Table S19 | `08` | `PartVI/TableS42_Sampling_Effort.csv`, `PartVI/TableS42b_Sampling_Effort_Robustness.csv`; the file names keep the earlier label "sampling effort", which the text no longer uses, because the number of records does not measure effort |
| Table S24, farming matrix | Table S23 | `05` | `PartV/TableS_PartV_Matrix_Uncoupled.csv` |
| Table S25, genus-level associations | Table S22 | `03` | `Table_S_PartIII_EffectByGenus.csv`, `Table_S_PartIII_SlopeByGenus_Moderator.csv` |
| Tables S26 and S27, conservation value index | Tables S24 and S25 | ArcGIS Pro, outside the R chain | not in the repository |
| Figure S1, study area map | Figure 1 | ArcGIS Pro, outside the R chain | not in the repository |
| Figure S2, NMDS of Bray-Curtis dissimilarities of class area | Figure S4 | `01` | `PartI/FigureS_NMDS_BrayCurtis_Genus.tiff` |
| Figure S3, correlation matrix | Figure S1 | `02` | `PartII/FigS1_Collinearity_Pearson.tiff` |
| Figure S4, configuration ridgelines | Figure 3 | `01` | `PartI/Figure3_Ridgeline_Configuration.tiff` |
| Figure S5, NMDS on Hellinger distances | Figure 4 | `01` | `PartI/Figure1_NMDS_Composition_Genus.tiff` |
| Figure S6, RDA biplot | Figure 5 | `02` | `PartII/Figure_RDA_Biplot.tiff` |
| Figure S7, permutation null | Figure S6 | `05` | `PartV/Figure_PV_01_Null_Distribution.tiff` |
