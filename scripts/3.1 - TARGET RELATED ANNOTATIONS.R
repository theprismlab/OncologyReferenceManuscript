library(renv)
renv::restore()
library(tidyverse)

# 1. Load Base Material --------------------------------------------------------

compound_list <- data.table::fread("data/input_data/PRISMOncologyReferenceCompoundList.csv") 

univariate_lauc <- data.table::fread("data/biomarker_results/lauc_univariate_biomarkers.csv") 

related_genes <- data.table::fread("data/external_input/target_related_genes.csv") %>% 
  dplyr::filter(rank <= 100 | interaction_score > 0) %>% 
  dplyr::select(target_gene, related_gene, source, name) %>% 
  dplyr::distinct()


# 2. Annotating Univariate Correlates ------------------------------------------

parsed_features <- univariate_lauc %>%
  dplyr::distinct(feature_set, feature, GeneSymbolOfTargets) %>%
  # NEW: Save the exact original string to ensure the final join works perfectly
  dplyr::mutate(original_targets = GeneSymbolOfTargets) %>%
  tidyr::separate_rows(GeneSymbolOfTargets, sep = fixed(";")) %>%
  dplyr::filter(GeneSymbolOfTargets != "", !is.na(GeneSymbolOfTargets)) %>%
  dplyr::mutate(
    related_gene = dplyr::case_when(
      feature_set %in% c("CRISPR", "RNAi", "Expression", "CopyNumber") ~ feature,
      feature_set == "Mutation" ~ stringr::word(feature, 1, sep = fixed(".")),
      feature_set == "Fusion" ~ feature, 
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(related_gene)) %>%
  tidyr::separate_rows(related_gene, sep = fixed("--"))

related_annotations <- parsed_features %>%
  dplyr::inner_join(
    related_genes,
    by = c("GeneSymbolOfTargets" = "target_gene", "related_gene" = "related_gene")
  ) %>%
  tidyr::separate_rows(source, sep = fixed(";")) %>%
  tidyr::separate_rows(name, sep = fixed(";")) %>%
  # NEW: Group by the original unsplit target string instead
  dplyr::group_by(feature, feature_set, original_targets) %>%
  dplyr::summarise(
    relation_source = paste0(sort(unique(source)), collapse = ";"),
    relation_name = paste0(sort(unique(name)), collapse = ";"),
    .groups = "drop"
  )

univariate_lauc_updated <- univariate_lauc %>%
  # NEW: Join using original_targets
  dplyr::left_join(
    related_annotations, 
    by = c("feature", "feature_set", "GeneSymbolOfTargets" = "original_targets")
  ) %>%
  dplyr::mutate(
    status = dplyr::case_when(
      !is.na(relation_source) & status != "Target" ~ paste0(status, " (Target-Related)"),
      TRUE ~ status
    )
  )

univariate_lauc_updated %>%
  readr::write_csv("data/biomarker_results/lauc_univariate_biomarkers_updated_status.csv")

# 3. Annotating Variable Importances -------------------------------------------

importances <- data.table::fread("data/biomarker_results/variable_importances.csv")

# Create a clean, pre-aggregated dictionary of annotations
annotated_vars <- importances %>%
  dplyr::distinct(CompoundName, var) %>%
  dplyr::mutate(
    feature_set = stringr::word(var, 1, sep = fixed("_")),
    feature = stringr::word(var, 2, -1, sep = fixed("_"))
  ) %>%
  dplyr::left_join(
    compound_list %>% dplyr::select(CompoundName, GeneSymbolOfTargets), 
    by = "CompoundName"
  ) %>%
  dplyr::filter(!is.na(GeneSymbolOfTargets), GeneSymbolOfTargets != "") %>%
  tidyr::separate_rows(GeneSymbolOfTargets, sep = fixed(";")) %>%
  dplyr::rename(target_gene = GeneSymbolOfTargets) %>%
  dplyr::mutate(
    related_gene = dplyr::case_when(
      feature_set %in% c("CRISPR", "RNAi", "EXP", "CN") ~ feature,
      feature_set == "MUT" ~ stringr::word(feature, 1, sep = fixed(".")),
      feature_set == "FUS" ~ feature,
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(related_gene)) %>%
  tidyr::separate_rows(related_gene, sep = fixed("--")) %>%
  dplyr::left_join(
    related_genes,
    by = c("target_gene", "related_gene")
  ) %>%
  dplyr::mutate(
    is_target = (related_gene == target_gene),
    source = dplyr::if_else(is_target, "Target", source),
    name = dplyr::if_else(source == "Target", NA_character_, name)
  ) %>%
  dplyr::filter(!is.na(source)) %>%
  # NEW: Aggregate the dictionary BEFORE joining to the main table
  dplyr::group_by(CompoundName, var) %>%
  dplyr::summarise(
    source = dplyr::if_else(
      any(source == "Target", na.rm = TRUE), 
      "Target",
      paste0(sort(unique(stats::na.omit(source))), collapse = ";")
    ),
    name = dplyr::if_else(
      any(source == "Target", na.rm = TRUE), 
      "Annotations",
      paste0(sort(unique(stats::na.omit(name))), collapse = ";")
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    source = dplyr::na_if(source, ""),
    name = dplyr::na_if(name, "")
  )

# Safely append the aggregated annotations to the main table
importances_updated <- importances %>%
  dplyr::left_join(annotated_vars, by = c("CompoundName", "var"))

importances_updated %>%
  readr::write_csv("data/biomarker_results/variable_importances_updated_status.csv")






