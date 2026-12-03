# Where each table and figure comes from

The files written by the scripts are named after the part of the chain that produces them, while the
monograph and its supplementary material number their tables and figures in reading order. The two
numbering schemes do not coincide, so this file maps one onto the other. Every number reported in the
two documents can be traced to a row of a file listed here, except where a row says otherwise.

This map follows the final version of the monograph, defended on 2 December 2026, and of its
supplementary material, renumbered on 3 December 2026 in the order in which the monograph cites each
item. The column "Earlier number" gives the number used until 2 December 2026. File names, script
comments and `SCRIPTS.md` keep the earlier numbers.

Paths are relative to `Outputs/Manuscrito/`, where the scripts write; the archived copies in this
repository are in the subfolders of `Outputs/` with the same names.

## Main text

| Item | Produced by | File |
|---|---|---|
| Figure 1, study area map | ArcGIS Pro, outside the R chain | not in the repository |
| Figure 2, composition ridgelines | `01` | `PartI/Figure2_Ridgeline_Composition.tiff` |
| Figure 3, configuration ridgelines | `01` | `PartI/Figure3_Ridgeline_Configuration.tiff` |
| Figure 4, NMDS on Hellinger distances | `01` | `PartI/Figure1_NMDS_Composition_Genus.tiff` |
| Table 1, PERMANOVA of composition among the nine taxa | `01` | taxon alone, with the adjusted R2 in the column `R2_adj`: `PartI/TableS4_PERMANOVA_Global.csv`; taxon after the Moran eigenvector maps, and the partition between taxon and space: `PartI/TableS_Spatial_Species_Test.csv` |
| Section 4.1, bivariate correlations with their p values | outside the R chain | Pearson correlations on the 67 units, computed on 3 December 2026 from `Dados/Processados/Data_Raw_FINAL.csv` (repository root) and `PartVI/Records_Per_Unit.csv`; no script writes them |
| Figure 5, RDA biplot | `02` | `PartII/Figure_RDA_Biplot.tiff` |
| Table 2, tests of each RDA term adjusted for all the others | `02` | `PartII/TableII_4_RDA_Anova_Marginal.csv` |
| Section 4.3, RDA biplot scores and the correlation of the first-axis site scores with forest cover | `02` | `PartII/TableII_4c_RDA_Biplot_Scores.csv`, `PartII/TableII_4d_RDA_Axis1_Forest.csv` |
| Section 4.3, variation partitioning | `02` | `PartII/TableII_3_VP_Fractions.csv`, `PartII/TableII_3_VP_Significance.csv`; the global spatial test is in `PartII/TableII_4_RDA_GlobalSummary.csv` and, with the outcome of the selection, in `PartII/TableII_2a_MEM_Global_Test.csv` |
| Table 3, full a priori model | `03` | `Table_S_PartIII_ConfirmatoryModel.csv`; the sums of Akaike weights of the last column are in `Table_S_PartIII_VariableImportance.csv` |
| Figure 6, coefficients of the reported model | `05` | `PartV/Figure_PV_02_Reported_Model_Coefficients.tiff` |
| Table 4, reported model of envelope extent | `05` | `PartV/TableS_PartV_Uncoupled_Model.csv` |
| Figure 7, genus-level effect heatmap | `03` | `Figure_PIII_08_Effect_Heatmap.tiff` |
| Figure 8, conservation value index | ArcGIS Pro, outside the R chain | not in the repository; Section 3 of the supplementary material states the steps |

## Supplementary material

| Item | Earlier number | Produced by | File |
|---|---|---|---|
| Table S1, land cover classes | S1 | written by hand | no producing script |
| Table S2, landscape metrics | S2 | written by hand | no producing script |
| Table S3, dispersal distances and the search radius of the proximity index | S2b | computed by hand | `Dados/Processados/homerange_csv.CSV` (repository root), with d = 7 √A for each taxon |
| Table S4, variance inflation factors | S9, S10 | `02` | `PartII/TableII_1_VIF_RDA.csv`, `PartII/TableII_1_VIF_VP.csv` |
| Table S5, algebraic coupling | S28e | `05` | `PartV/TableS_PartV_Identity_and_PartialCorrelations.csv` |
| Table S6, permutation tests of the RDA | S39, S39b, S39c | `02` | `PartII/TableII_4b_RDA_Transformation_Comparison.csv`, `PartII/TableII_5_Response_Size_Dependence.csv`, `PartII/TableII_4_RDA_Anova_Terms_Sequential.csv`, `PartII/TableII_4e_RDA_Without_Patch_Density.csv` |
| Table S7, choice of the response distribution | S16, S17 | `03` | `Table_S_PartIII_ModelComparison.csv`, `Table_S_PartIII_Diagnostics.csv` |
| Table S8, composition by taxon | S3, S4 | `01` | `PartI/Table3_Medians_Composition_PLAND.csv`, `PartI/Table3b_Medians_MinorClasses.csv`, `PartI/Table1_Composition_By_Species.csv`, `PartI/Table1b_MinorClasses_And_LPI_By_Species.csv` |
| Table S9, configuration of forest by taxon | S5, S6 | `01` | `PartI/Table4_Medians_Configuration.csv`, `PartI/Table2_Configuration_By_Species.csv` |
| Table S10, robustness of the comparison among taxa | S14c, S14b | `01` | `PartI/TableS_Spatial_Residual_Correlogram.csv`, `PartI/TableS_Spatial_Species_Test.csv`, `PartI/TableS_Sensitivity_Composition_Tests.csv`; the stress and the axis correlations of each NMDS are in `PartI/TableS_Sensitivity_NMDS_Axes.csv`, and the variance of each class on the Hellinger and log-ratio scales in `PartI/TableS_Sensitivity_Class_Variance.csv` |
| Table S11, envfit | S7 | `01` | `PartI/TableS2_Envfit_Configuration.csv` |
| Table S12, comparison of composition between taxa | S11, S12 | `01` | `PartI/TableS3_Betadisper.csv` (taxon rows), `PartI/TableS5_PERMANOVA_Pairwise_Species.csv` |
| Table S13, variation partitioning | S38b, S38 | `02`, `06` | `PartII/TableII_2a_MEM_Global_Test.csv`, `PartII/TableII_2_MEMs_Selected.csv`, `PartII/TableII_6_MEM_Global_Tests.csv`, `PartII/TableII_6c_Moran_I_Residuals.csv`, `PartII/TableII_3c_VP_Fractions_Without_Ratio_Metrics.csv`, `PartII/TableII_3d_VP_Sensitivity_Summary.csv` |
| Table S14, permutation null | S28b, S28c | `05` | `PartV/TableS_PartV_NullSimulation.csv`, `PartV/TableS_PartV_AICc_Under_Null.csv` |
| Table S15, a priori model and selection uncertainty | S18a, S18, S19, S18b | `03` | `Table_S_PartIII_ConfirmatoryModel.csv`, `Table_S_PartIII_VIF.csv`, `Table_S_PartIII_Dredge_FullTable.csv`, `Table_S_PartIII_Averaging_FullVsConditional.csv` |
| Table S16, gain from the interaction | S28f | `05` | `PartV/TableS_PartV_Interaction_Gain.csv` |
| Table S17, sensitivity to spatial structure and to overlap | S34, S34b, S41 | `03`, `06`, `05` | `Table_S_PartIII_SpatialSensitivity.csv`, `PartII/TableII_6b_Reported_Model_With_MEMs.csv`, `PartII/TableII_6c_Moran_I_Residuals.csv`, `PartII/TableII_6d_DHARMa_Reported_Model.csv`, `PartV/TableS_PartV_Spatial_Thinning.csv` |
| Table S18, six specifications | S28a | `05` | `PartV/TableS_PartV_Specifications.csv` |
| Table S19, number of records and envelope extent | S42, S42b | `08` | `PartVI/TableS42_Sampling_Effort.csv`, `PartVI/TableS42b_Sampling_Effort_Robustness.csv`; the file names keep the earlier label "sampling effort", which the text no longer uses, because the number of records does not measure effort |
| Table S20, separability of forest configuration from amount | S30, S31, S22 | `05`, `03` | `PartV/TableS_PartV_Proximity_Amount_Correlations.csv`, `PartV/TableS_PartV_Proximity_Conditioned.csv`, `Table_S_PartIII_FRAC_Area_Correlation.csv` |
| Table S21, criteria and leave-one-out error | S35 | `05` | `PartV/TableS_PartV_CV_And_BIC.csv` |
| Table S22, genus-level associations | S24, S29 | `03` | `Table_S_PartIII_EffectByGenus.csv`, `Table_S_PartIII_SlopeByGenus_Moderator.csv` |
| Table S23, farming matrix | S40 | `05` | `PartV/TableS_PartV_Matrix_Uncoupled.csv`; the second specification in the file, with matrix patch density, contains a ratio of the window and is a contrast, not an uncoupled estimate |
| Tables S24 and S25, conservation value index | S36, S37 | ArcGIS Pro, outside the R chain | not in the repository |
| Figure S1, correlation matrix | S1 | `02` | `PartII/FigS1_Collinearity_Pearson.tiff` |
| Figure S2, response transformation | S2 | `03` | `Figure_PIII_01_Response_Transformation.tiff` |
| Figure S3, residual plots of the retained Gamma model | S6 | `03` | `Figure_PIII_06_Residual_Diagnostics.tiff` |
| Figure S4, NMDS of Bray-Curtis dissimilarities of class area | S1b | `01` | `PartI/FigureS_NMDS_BrayCurtis_Genus.tiff`; the fitted vectors are in `PartI/TableS_BrayCurtis_Envfit.csv` |
| Figure S5, variation partitioning | S8 | `02` | `PartII/Figure_VP_Venn.tiff` |
| Figure S6, permutation null | S9 | `05` | `PartV/Figure_PV_01_Null_Distribution.tiff` |
| Figure S7, coefficients of the a priori set | S10 | `03` | `Figure_PIII_02_Coefficient_ForestPlot.tiff` |

## Files the scripts still write that the final text does not show

The supplementary material was shortened on 3 December 2026. The scripts were not changed, so they still
write the files below. Each is kept as a record of a check made during the analysis.

| Earlier number | Produced by | File | Why it left the text |
|---|---|---|---|
| S8, S13, S14, pairwise PERMANOVA by genus, diet and locomotion | `01` | `PartI/TableS5_PERMANOVA_Pairwise_Genus.csv`, `..._Diet.csv`, `..._Locomotion.csv`, `PartI/TableS_BrayCurtis_PERMANOVA_Pairwise_Genus.csv`, `..._Species.csv` | only taxon is tested in the final text |
| S15, descriptive statistics | `03` | `Table_S_PartIII_DescriptiveStatistics.csv` | not cited |
| S20 and Figure S3, variable importance | `03` | `Table_S_PartIII_VariableImportance.csv`, `Figure_PIII_03_Variable_Importance.tiff` | the sums of weights are in Table 3 and Table S15 |
| S21, S23, Figures S4 and S5, stability, matrix model, partial effects, observed against predicted | `03` | `Table_S_PartIII_StabilityCheck.csv`, `Table_S_PartIII_Sensitivity_MatrixModel.csv`, `Figure_PIII_04_Partial_Effects.tiff`, `Figure_PIII_05_Observed_vs_Predicted.tiff`, `Table_S_PartIII_ObsPred_R2.csv` | diagnostics of the coupled model, superseded by the permutation null and the reported model |
| S25 and Figure S7, genus-level Spearman correlations | `03` | `Table_S_PartIII_MetricAssociation_ByGenus.csv`, `Figure_PIII_07_Metric_Association_Heatmap.tiff` | repeated Table S22 and Figure 7 |
| S26, mixed-model coupling controls | `04` | `TableS28_Geometric_Coupling.csv` | superseded by the permutation null |
| S27, sample sizes | `01`, `02` | `PartI/TableS_Sample_Sizes_PartI.csv`, `PartII/TableII_0_Sample_Sizes.csv` | every analysis uses the 67 units |
| S28d, decision table | `05` | `PartV/TableS_PartV_Decision.csv` | repeated Tables S14 and S18 |
| S32, S33, recomputation of the class metrics | `00` | `Part0/TableS_Recompute_Agreement.csv`, `Part0/TableS_Repaired_Cells.csv` | reduced to one sentence in Section 1.2 of the supplementary material; the checks stay here |

## Codes used in the figures

Figure S1 and the RDA biplot (Figure 5) use the codes of Table 2: the suffix F marks a metric of forest,
A of the farming matrix, and H of herbaceous and shrub vegetation. Elevation and human population
density are written in full.

## Which model the figures of script 03 show

Section 5.2 of script `03` chooses the retained specification among the models within two AICc units,
by the smaller cross-validated error and, where none is available, by the smaller number of parameters.
On these data that is the Gamma model with a logarithmic link and the a priori interaction, so
`global_model` is a `glm`, and Figure S3 shows that model.
