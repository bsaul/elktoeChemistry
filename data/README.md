# ELKTOE CHEMISTRY DATA MANIFEST

Generated on: 2026-01-16

## Files

- `element_info.csv`
- `element_info.rds`
- `lower_detection_limits.csv`
- `lower_detection_limits.rds`
- `valve_chemistry.csv`
- `valve_chemistry.rds`
- `valve_data_chemistry.csv`
- `valve_data_distance.csv`
- `valve_data_lod.csv`
- `valve_data_measures.csv`
- `valve_data.csv`
- `valve_data.rds`
- `valve_measurements.csv`
- `valve_measurements.rds`

## Data Dictionary

### valve_chemistry

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| distance | numeric | Distance along the transect (microns) |
| Pb208_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| Ca43_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| Mg_ppm_m24 | numeric |  |
| Mg_ppm_m25 | numeric |  |
| Cr_ppm_m53 | numeric |  |
| Mn_ppm_m55 | numeric |  |
| Fe_ppm_m57 | numeric |  |
| Co_ppm_m59 | numeric |  |
| Ni_ppm_m60 | numeric |  |
| Cu_ppm_m63 | numeric |  |
| Cu_ppm_m65 | numeric |  |
| Zn_ppm_m66 | numeric |  |
| Zn_ppm_m68 | numeric |  |
| As_ppm_m75 | numeric |  |
| Se82_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| Kr83_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| Sr_ppm_m88 | numeric |  |
| Mo_ppm_m95 | numeric |  |
| Cd_ppm_m111 | numeric |  |
| Sn_ppm_m118 | numeric |  |
| Ba_ppm_m138 | numeric |  |
| Hg_ppm_m202 | numeric |  |
| Pb_ppm_m208 | numeric |  |
| U_ppm_m238 | numeric |  |

### lod

| Column | Type | Description |
|---|---|---|
| element | character | Chemical element symbol |
| drawer | numeric |  |
| lod | numeric | Lower Limit of Detection |

### valve_measurements

| Column | Type | Description |
|---|---|---|
| drawer | numeric |  |
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| from | character |  |
| to | character |  |
| distance | numeric | Distance along the transect (microns) |
| layer_transition | character |  |
| annuli_transition | character |  |
| is_layer | logical |  |
| is_annuli | logical |  |

### valve_data

**Note**: Contains nested list columns: `chemistry, measures, lod, distance`. These are exported as separate CSVs (e.g., `valve_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| chemistry | list |  |
| measures | list |  |
| drawer | numeric |  |
| lod | list | Lower Limit of Detection |
| distance | list | Distance along the transect (microns) |
| A | logical |  |
| B | logical |  |
| C | logical |  |
| D | logical |  |
| E | logical |  |
| F | logical |  |
| G | logical |  |
| H | logical |  |
| I | logical |  |
| J | logical |  |
| K | logical |  |
| L | logical |  |
| M | logical |  |
| U | logical |  |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| river | character | River name |
| species | character | Mussel species |
| dead | numeric |  |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| n_annuli | numeric |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |

### valve_data_chemistry

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| chemistry_Mg_ppm_m24 | numeric |  |
| chemistry_Mg_ppm_m25 | numeric |  |
| chemistry_Cr_ppm_m53 | numeric |  |
| chemistry_Mn_ppm_m55 | numeric |  |
| chemistry_Fe_ppm_m57 | numeric |  |
| chemistry_Co_ppm_m59 | numeric |  |
| chemistry_Ni_ppm_m60 | numeric |  |
| chemistry_Cu_ppm_m63 | numeric |  |
| chemistry_Cu_ppm_m65 | numeric |  |
| chemistry_Zn_ppm_m66 | numeric |  |
| chemistry_Zn_ppm_m68 | numeric |  |
| chemistry_As_ppm_m75 | numeric |  |
| chemistry_Sr_ppm_m88 | numeric |  |
| chemistry_Mo_ppm_m95 | numeric |  |
| chemistry_Cd_ppm_m111 | numeric |  |
| chemistry_Sn_ppm_m118 | numeric |  |
| chemistry_Ba_ppm_m138 | numeric |  |
| chemistry_Hg_ppm_m202 | numeric |  |
| chemistry_Pb_ppm_m208 | numeric |  |
| chemistry_U_ppm_m238 | numeric |  |
| chemistry_obs | integer |  |
| drawer | numeric |  |
| A | logical |  |
| B | logical |  |
| C | logical |  |
| D | logical |  |
| E | logical |  |
| F | logical |  |
| G | logical |  |
| H | logical |  |
| I | logical |  |
| J | logical |  |
| K | logical |  |
| L | logical |  |
| M | logical |  |
| U | logical |  |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| river | character | River name |
| species | character | Mussel species |
| dead | numeric |  |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| n_annuli | numeric |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |

### valve_data_measures

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| measures_drawer | numeric |  |
| measures_from | character |  |
| measures_to | character |  |
| measures_distance | numeric |  |
| measures_layer_transition | character |  |
| measures_annuli_transition | character |  |
| measures_is_layer | logical |  |
| measures_is_annuli | logical |  |
| drawer | numeric |  |
| A | logical |  |
| B | logical |  |
| C | logical |  |
| D | logical |  |
| E | logical |  |
| F | logical |  |
| G | logical |  |
| H | logical |  |
| I | logical |  |
| J | logical |  |
| K | logical |  |
| L | logical |  |
| M | logical |  |
| U | logical |  |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| river | character | River name |
| species | character | Mussel species |
| dead | numeric |  |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| n_annuli | numeric |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |

### valve_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| drawer | numeric |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| A | logical |  |
| B | logical |  |
| C | logical |  |
| D | logical |  |
| E | logical |  |
| F | logical |  |
| G | logical |  |
| H | logical |  |
| I | logical |  |
| J | logical |  |
| K | logical |  |
| L | logical |  |
| M | logical |  |
| U | logical |  |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| river | character | River name |
| species | character | Mussel species |
| dead | numeric |  |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| n_annuli | numeric |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |

### valve_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| drawer | numeric |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| distance_Pb208_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| distance_Ca43_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| distance_Se82_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| distance_Kr83_CPS | numeric | Counts Per Second (raw ICP-MS signal) |
| distance_drawer | numeric |  |
| distance_idref_method | factor |  |
| distance_idt | character |  |
| distance_best_method | character |  |
| A | logical |  |
| B | logical |  |
| C | logical |  |
| D | logical |  |
| E | logical |  |
| F | logical |  |
| G | logical |  |
| H | logical |  |
| I | logical |  |
| J | logical |  |
| K | logical |  |
| L | logical |  |
| M | logical |  |
| U | logical |  |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| river | character | River name |
| species | character | Mussel species |
| dead | numeric |  |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| n_annuli | numeric |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |

### element_info

| Column | Type | Description |
|---|---|---|
| element | character | Chemical element symbol |
| symb | character | Element symbol |
| element_label | character |  |
| name | character | Element name |
| group | integer |  |
| period | integer |  |
| type | character |  |
| mass | numeric | Atomic mass |
| color | character |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |



### Added from Prepare Analysis Data

## Data Dictionary (Analysis Data)

### prepared_analysis_data

**Note**: Contains nested list columns: `chemistry, distance, lod`. These are exported as separate CSVs (e.g., `prepared_analysis_data_COLUMNNAME.csv`).

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| chemistry | list |  |
| distance | list | Distance along the transect (microns) |
| lod | list | Lower Limit of Detection |
| transect_filter | list |  |

### prepared_analysis_data_distance

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| distance_distance | numeric |  |
| distance_layer | character |  |
| distance_annuli | character |  |
| distance_obs | integer |  |
| transect_filter | list |  |

### prepared_analysis_data_lod

| Column | Type | Description |
|---|---|---|
| id | character | Unique specimen identifier |
| transect | character | Laser ablation transect identifier (L/R/C) |
| river | character | River name |
| site | character | Site name |
| site_num | integer | Numeric site identifier |
| species | character | Mussel species |
| baseline_volume | numeric |  |
| baseline_width | numeric | Shell width (mm) |
| baseline_length | numeric | Shell length (mm) |
| baseline_height | numeric | Shell height (mm) |
| baseline_weight | numeric | Weight measurement (g) |
| n_annuli | numeric |  |
| drawer | numeric |  |
| dead | numeric |  |
| prop_weight_lost | numeric | Weight measurement (g) |
| moribund | numeric |  |
| final_status | ordered/factor |  |
| agrp_any_A | logical |  |
| agrp_any_B | logical |  |
| agrp_first_transect | logical |  |
| agrp_first_transect_with_A | logical |  |
| agrp_first_transect_with_B | logical |  |
| agrp_first_transect_with_AB | logical |  |
| agrp_transect_most_A | logical |  |
| lod_element | character |  |
| lod_lod | numeric |  |
| transect_filter | list |  |

