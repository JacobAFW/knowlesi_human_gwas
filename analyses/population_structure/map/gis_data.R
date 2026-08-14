library(tidyverse)
library(janitor)
library(readxl)

full_data <- read.table("samples.txt") %>%
    filter(!grepl("Control", V1)) %>% 
    rename(Sample = V1) %>%
    mutate(Sample = str_to_upper(Sample)) %>%
    left_join(
        read_csv("/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/data/metadata/full_dataset_011223.csv") %>%
            select(studycode, sevemal, parasitemia, age, sex, enroldate, ethnicity) %>%
            rename(Sample = studycode) %>%
            mutate(Sample = str_to_upper(Sample))
    ) %>%
    mutate(sevemal = ifelse(grepl("Um", sevemal), "Um", 
        ifelse(sevemal == "1" | grepl("Sm", sevemal), "Sm",
        ifelse(sevemal == "0"| grepl("Um", sevemal), "Um", .$sevemal)))) %>%
    add_column(long = NA, lat = NA)

# Controls    
control_data <- full_data %>%
    #filter(is.na(parasitemia) & is.na(sevemal)) %>% 
    filter(grepl("QEC", Sample)) %>% 
    select(!c(sevemal, parasitemia)) %>% 
    left_join(
        read_xlsx("QECK_QEC_QECF_controls_combined_3.2.21.xlsx") %>%
            add_column(sevemal = "Control") %>%
            add_column(parasitemia = NA) %>%
            add_column(long = NA, lat = NA) %>%
            select(code, sevemal, parasitemia, age, sex, enroldate = enrodate, long, lat) %>%
            rename(Sample = code)
    ) %>%
    add_column(case = "Control") 


# Case Control - controls and cases
cc_data <- full_data %>%
    filter(grepl("CCK", Sample) | grepl("CCM", Sample)) %>%
    select(Sample) %>%
    left_join(
        read_xlsx("A_CC_master_19.6.16.xlsx") %>%
            rename(Sample = studyid)
    ) %>%
    select(Sample, case, code, gend, age, pc, sevemal, lat = y_lat_final, long = x_long_final, ethnicity = ethn, enroldate = enrodate) %>%
    mutate(sample2 = code) %>% 
    rename(sevemal2 = sevemal) %>%
    left_join(
        read_csv("/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/data/metadata/full_dataset_011223.csv") %>%
            select(studycode, sevemal, parasitemia, age) %>%
            rename(sample2 = studycode) %>%
            mutate(sample2 = str_to_upper(sample2))
    ) %>% 
    mutate(parasitemia = ifelse(is.na(parasitemia), pc, parasitemia)) %>%
    mutate(sevemal = ifelse(is.na(sevemal), sevemal2, sevemal)) %>%
    mutate(sevemal = ifelse(grepl("Um", sevemal), "Um", 
        ifelse(sevemal == "1" | grepl("Sm", sevemal), "Sm",
        ifelse(sevemal == "0"| grepl("Um", sevemal), "Um", .$sevemal)))) %>%
    mutate(sex = ifelse(grepl("F", gend), "F", ifelse(grepl("M", gend), "M", gend))) %>% 
    select(Sample, case, sevemal, parasitemia, age, sex, lat, long, ethnicity, enroldate)

# join back to full_data to see what is still missing

complete_data <- full_data %>% 
    na.omit() %>%
    add_column(case = "Case") %>% 
    rbind(control_data) %>% 
    rbind(cc_data)

hospcount_data <- full_data %>%
    select(Sample) %>%
    anti_join(
        complete_data %>% 
            select(Sample), 
        "Sample") %>% 
    left_join(
        read_xlsx("Sabah_MASTER_patientsummary_22.2.23.xlsx") %>%
            select(Sample = code, sevemal = sevmal_baseline, parasitemia = hospcount, age, sex, ethnicity = ethnic, enroldate = datenrol) # samples that don't have study parasitemia and so we use hosp count
    ) %>%
    mutate(sevemal = ifelse(grepl("Um", sevemal), "Um",
        ifelse(grepl("Sm", sevemal), "Sm", sevemal))) %>%
    add_column(case = "Case", long = NA, lat = NA)

complete_data <- complete_data %>% 
    rbind(
        hospcount_data %>%
            filter(!is.na(parasitemia)) 
        ) 

ic_data <- full_data %>%
    select(Sample, sevemal, parasitemia, age, sex) %>%
    anti_join(
        complete_data %>% 
            select(Sample), 
        "Sample") %>% 
    select(-parasitemia) %>%
    left_join(
        read_xlsx("Sabah_MASTER_patientsummary_22.2.23.xlsx") %>%
            select(code, icnum) %>%
            rename(Sample = code) 
    )  %>% 
    mutate(icnum = ifelse(grepl("NA", icnum), NA, icnum)) %>%
    left_join(
        read_xlsx("SMS_Single_Mastersheet-06-02-2022.xlsx", sheet = 4) %>%
            select(icnum = nt_ic, parasitemia = idskks_parasitecount, lat = jkns_latitudegis, long = jkns_longitudegis, enroldate = date_of_hosp_admission) %>% 
            mutate(icnum = ifelse(grepl("NA", icnum), NA, icnum)) %>%
            mutate(enroldate = case_when(
                is.na(enroldate) ~ as.POSIXct(NA),
                is.numeric(enroldate) ~ as.POSIXct(as.Date(as.numeric(enroldate), origin = "1899-12-30")),
                is.character(enroldate) ~ tryCatch(as.POSIXct(enroldate), error = function(e) as.POSIXct(NA)),
                TRUE ~ as.POSIXct(NA)
            )), na_matches = "never"
    ) %>%
    select(!icnum) %>%
    add_column(case = "Case", ethnicity = NA)

complete_data <- complete_data %>% 
    rbind(ic_data) %>%
    filter(!is.na(age))


# adding updated controls
updated_controls <- full_data %>%
    select(Sample, sevemal, parasitemia, age, sex) %>%
    anti_join(
        complete_data %>% 
            select(Sample), 
        "Sample") %>% 
    select(Sample) %>%
    left_join(
        read_xlsx("QECK_QEC_QECF_controls_combined_19.6.24.xlsx") %>% 
                add_column(long = NA, lat = NA) %>%
                select(code, age, sex, enroldate = enrodate, long, lat, ethnicity = ethnic) %>%
                rename(Sample = code) 
    ) %>%
    mutate(sex = ifelse(grepl("F", sex), "F", ifelse(grepl("M", sex), "M", NA))) %>%
    add_column(sevemal = "Control", parasitemia = NA, case = "Control") %>%
    mutate(enroldate = case_when(
        is.na(enroldate) ~ as.POSIXct(NA),
        is.numeric(enroldate) ~ as.POSIXct(as.Date(as.numeric(enroldate), origin = "1899-12-30")),
        is.character(enroldate) ~ tryCatch(as.POSIXct(enroldate), error = function(e) as.POSIXct(NA)),
        TRUE ~ as.POSIXct(NA)
        )
    )

complete_data <- complete_data %>% 
    rbind(updated_controls) %>%
    arrange(sevemal) %>%
    mutate(sevemal = ifelse(grepl("UM", sevemal), "Um", 
        ifelse(grepl("SM", sevemal), "Sm", sevemal))) %>%
    mutate(sevemal = ifelse(case == "Control", "Control", sevemal)) 

complete_data %>%
    filter(case != "Control") %>%
    write_tsv("gwas_metadata_2.tsv")


# Chasing more missing data

complete_data %>%
    filter(case != "Control") %>%
    summarise(
        missing_long_after = sum(is.na(long)),
        missing_lat_after = sum(is.na(lat)),
        missing_ethnicity_after = sum(is.na(ethnicity))
    )


# -------------------------------------------------------------------------
# Chasing more missing data
# Fill only missing long / lat / ethnicity without overwriting existing data
# -------------------------------------------------------------------------

clean_missing_string <- function(x) {
    x <- as.character(x)
    x <- str_trim(x)
    x[x %in% c("", "NA", "N/A", "NULL", "NaN", "na", "n/a")] <- NA
    x
}

# Helper to parse coordinates safely
clean_coord <- function(x) {
    x <- clean_missing_string(x)
    suppressWarnings(as.numeric(x))
}

# -------------------------------------------------------------------------
# 1. Sample -> cccode / icnum from Sabah master
# -------------------------------------------------------------------------
sample_link_lookup <- read_xlsx("Sabah_MASTER_patientsummary_22.2.23.xlsx") %>%
    clean_names() %>%
    transmute(
        Sample = str_to_upper(clean_missing_string(code)),
        cccode = str_to_upper(clean_missing_string(cccode)),
        icnum  = clean_missing_string(icnum)
    ) %>%
    distinct(Sample, .keep_all = TRUE)

# -------------------------------------------------------------------------
# 2. cccode -> backup GPS + ethnicity from CC master
# Keep one row per cccode
# -------------------------------------------------------------------------
cc_backup_lookup <- read_xlsx("A_CC_master_19.6.16.xlsx") %>%
    clean_names() %>%
    transmute(
        cccode = str_to_upper(clean_missing_string(studyid)),
        cc_long = clean_coord(x_gpsbackup),
        cc_lat = clean_coord(y_gpsbackup),
        cc_ethnicity = clean_missing_string(ethn)
    ) %>%
    filter(!is.na(cccode)) %>%
    group_by(cccode) %>%
    summarise(
        cc_long = dplyr::first(na.omit(cc_long), default = NA_real_),
        cc_lat = dplyr::first(na.omit(cc_lat), default = NA_real_),
        cc_ethnicity = dplyr::first(na.omit(cc_ethnicity), default = NA_character_),
        .groups = "drop"
    )

# -------------------------------------------------------------------------
# 3. icnum -> GIS longitude/latitude from SMS master
# Keep one row per icnum
#
# You said the matching column is pcr_ic.
# If your actual file uses nt_ic instead, swap pcr_ic for nt_ic below.
# -------------------------------------------------------------------------
sms_geo_lookup <- read_xlsx("SMS_Single_Mastersheet-06-02-2022.xlsx", sheet = 4) %>%
    clean_names() %>%
    transmute(
        icnum = clean_missing_string(pcr_ic),
        sms_long = clean_coord(jkns_longitudegis),
        sms_lat = clean_coord(jkns_latitudegis)
    ) %>%
    filter(!is.na(icnum)) %>%
    group_by(icnum) %>%
    summarise(
        sms_long = dplyr::first(na.omit(sms_long), default = NA_real_),
        sms_lat = dplyr::first(na.omit(sms_lat), default = NA_real_),
        .groups = "drop"
    )

# -------------------------------------------------------------------------
# 4. Make sure existing long/lat are numeric before coalescing
# Also clean ethnicity strings so blank/"NA" values behave properly
# -------------------------------------------------------------------------
complete_data <- complete_data %>%
    mutate(
        long = clean_coord(long),
        lat = clean_coord(lat),
        ethnicity = clean_missing_string(ethnicity)
    )

# -------------------------------------------------------------------------
# 5. Join lookup tables and fill only missing fields
#
# Priority:
#   existing value in complete_data
#   -> CC backup values (cccode link)
#   -> SMS GIS values (icnum link; geo only)
# -------------------------------------------------------------------------
complete_data <- complete_data %>%
    left_join(sample_link_lookup, by = "Sample", na_matches = "never") %>%
    left_join(cc_backup_lookup, by = "cccode", na_matches = "never") %>%
    left_join(sms_geo_lookup, by = "icnum", na_matches = "never") %>%
    mutate(
        long = coalesce(long, cc_long, sms_long),
        lat = coalesce(lat, cc_lat, sms_lat),
        ethnicity = coalesce(ethnicity, cc_ethnicity)
    ) %>%
    select(-cccode, -icnum, -cc_long, -cc_lat, -cc_ethnicity, -sms_long, -sms_lat)

# -------------------------------------------------------------------------
# 6. Quick summary of what is still missing
# -------------------------------------------------------------------------
complete_data %>%
    filter(case != "Control") %>%
    summarise(
        missing_long = sum(is.na(long)),
        missing_lat = sum(is.na(lat)),
        missing_ethnicity = sum(is.na(ethnicity))
    )

# Optional: inspect unresolved rows
still_missing_geo_ethnicity <- complete_data %>%
    filter(case != "Control") %>%
    filter(is.na(long) | is.na(lat) | is.na(ethnicity))

still_missing_geo_ethnicity

# -------------------------------------------------------------------------
# 7. Rescue missing ethnicity for PACKNOW samples
#
# Goal:
#   For samples with the PCM prefix, fill ethnicity from the PACKNOW file
#   only when ethnicity is currently missing.
#
# Logic:
#   - keep existing ethnicity if already present
#   - if ethnicity is missing and Sample starts with "PCM", look up from PACKNOW
#   - otherwise leave as NA
# -------------------------------------------------------------------------

packnow_ethnicity_lookup <- read_xlsx("Copy_of_PACKNOW_baseline.xlsx") %>%
    clean_names() %>%
    transmute(
        Sample = str_to_upper(clean_missing_string(code)),
        packnow_ethnicity = clean_missing_string(ethnic)
    ) %>%
    filter(!is.na(Sample)) %>%
    group_by(Sample) %>%
    summarise(
        packnow_ethnicity = dplyr::first(na.omit(packnow_ethnicity), default = NA_character_),
        .groups = "drop"
    )

complete_data <- complete_data %>%
    left_join(packnow_ethnicity_lookup, by = "Sample", na_matches = "never") %>%
    mutate(
        ethnicity = case_when(
            !is.na(ethnicity) ~ ethnicity,
            is.na(ethnicity) & str_detect(Sample, "^PCM") ~ packnow_ethnicity,
            TRUE ~ ethnicity
        )
    ) %>%
    select(-packnow_ethnicity)

# Optional: check how many PCM ethnicity values were rescued
complete_data %>%
    filter(case != "Control") %>%
    summarise(
        pcm_missing_ethnicity_remaining = sum(str_detect(Sample, "^PCM") & is.na(ethnicity)),
        total_missing_ethnicity_remaining = sum(is.na(ethnicity))
    )

still_missing_geo_ethnicity <- complete_data %>%
    filter(case != "Control") %>%
    filter(is.na(long) | is.na(lat) | is.na(ethnicity))

still_missing_geo_ethnicity

complete_data %>%
    filter(case != "Control") %>%
    filter(is.na(ethnicity)) %>% head(20)




# -------------------------------------------------------------------------
# 8. Add district column and fill from linked metadata sources
#
# Goal:
#   Create a district column in complete_data.
#
# Priority:
#   1. existing district in complete_data (if it already exists)
#   2. Sabah master, matched directly by Sample
#   3. SMS master via icnum link, using pcr_district
#   4. otherwise remain NA
# -------------------------------------------------------------------------

# If complete_data does not yet have a district column, add one
if (!"district" %in% names(complete_data)) {
    complete_data <- complete_data %>%
        mutate(district = NA_character_)
}

# -------------------------------------------------------------------------
# 8a. Sample -> district from Sabah master
# -------------------------------------------------------------------------
sabahkan_district_lookup <- read_xlsx("Sabah_MASTER_patientsummary_22.2.23.xlsx") %>%
    clean_names() %>%
    transmute(
        Sample = str_to_upper(clean_missing_string(code)),
        district_sabah = clean_missing_string(district)
    ) %>%
    filter(!is.na(Sample)) %>%
    group_by(Sample) %>%
    summarise(
        district_sabah = dplyr::first(na.omit(district_sabah), default = NA_character_),
        .groups = "drop"
    )

# -------------------------------------------------------------------------
# 8b. Sample -> icnum from Sabah master
# Needed so we can patch district from SMS for samples still missing district
# -------------------------------------------------------------------------
sample_ic_lookup <- read_xlsx("Sabah_MASTER_patientsummary_22.2.23.xlsx") %>%
    clean_names() %>%
    transmute(
        Sample = str_to_upper(clean_missing_string(code)),
        icnum = clean_missing_string(icnum)
    ) %>%
    filter(!is.na(Sample)) %>%
    distinct(Sample, .keep_all = TRUE)

# -------------------------------------------------------------------------
# 8c. icnum -> district from SMS master
#
# You said the district field is pcr_district.
# If the IC column is actually nt_ic rather than pcr_ic in this file,
# swap pcr_ic below for nt_ic.
# -------------------------------------------------------------------------
sms_district_lookup <- read_xlsx("SMS_Single_Mastersheet-06-02-2022.xlsx", sheet = 4) %>%
    clean_names() %>%
    transmute(
        icnum = clean_missing_string(pcr_ic),
        district_sms = clean_missing_string(pcr_district)
    ) %>%
    filter(!is.na(icnum)) %>%
    group_by(icnum) %>%
    summarise(
        district_sms = dplyr::first(na.omit(district_sms), default = NA_character_),
        .groups = "drop"
    )

# -------------------------------------------------------------------------
# 8d. Fill district in complete_data
# -------------------------------------------------------------------------
complete_data <- complete_data %>%
    mutate(district = clean_missing_string(district)) %>%
    left_join(sabahkan_district_lookup, by = "Sample", na_matches = "never") %>%
    left_join(sample_ic_lookup, by = "Sample", na_matches = "never") %>%
    left_join(sms_district_lookup, by = "icnum", na_matches = "never") %>%
    mutate(
        district = coalesce(district, district_sabah, district_sms)
    ) %>%
    select(-district_sabah, -icnum, -district_sms)

# -------------------------------------------------------------------------
# 9. Harmonise district names
#
# This standardises whitespace/case and converts to title case.
# You can later add manual recoding for known spelling variants.
# -------------------------------------------------------------------------
complete_data <- complete_data %>%
    mutate(
        district = district %>%
            clean_missing_string() %>%
            str_squish() %>%
            str_to_lower() %>%
            str_to_title()
    )

# Optional: add manual harmonisation for known variants
# Uncomment and edit as needed
# complete_data <- complete_data %>%
#     mutate(
#         district = case_when(
#             district %in% c("Kota Marudu") ~ "Kota Marudu",
#             district %in% c("Kudat") ~ "Kudat",
#             district %in% c("Ranau") ~ "Ranau",
#             district %in% c("Keningau") ~ "Keningau",
#             district %in% c("Tambunan") ~ "Tambunan",
#             district %in% c("Tenom") ~ "Tenom",
#             district %in% c("Nabawan") ~ "Nabawan",
#             district %in% c("Tongod") ~ "Tongod",
#             district %in% c("Telupid") ~ "Telupid",
#             district %in% c("Lahad Datu") ~ "Lahad Datu",
#             district %in% c("Kinabatangan") ~ "Kinabatangan",
#             district %in% c("Beluran") ~ "Beluran",
#             district %in% c("Sandakan") ~ "Sandakan",
#             district %in% c("Pitas") ~ "Pitas",
#             district %in% c("Kota Belud") ~ "Kota Belud",
#             TRUE ~ district
#         )
#     )

# -------------------------------------------------------------------------
# 10. Summary of district completeness
# -------------------------------------------------------------------------
complete_data %>%
    filter(case != "Control") %>%
    summarise(
        n_case_samples = n(),
        n_missing_district = sum(is.na(district)),
        prop_missing_district = round(mean(is.na(district)), 3),
        n_with_district = sum(!is.na(district))
    )

# Number of samples per district
complete_data %>%
    filter(case != "Control") %>%
    count(district, sort = TRUE)

# Optional: inspect the remaining samples with no district
complete_data %>%
    filter(case != "Control", is.na(district)) %>%
    select(Sample, age, sex, enroldate, ethnicity, sevemal, parasitemia, district)



# -------------------------------------------------------------------------
# 11. Harmonise district names and fix obvious duplicates / typos
# -------------------------------------------------------------------------

clean_district_name <- function(x) {
    x %>%
        as.character() %>%
        str_replace_all("_", " ") %>%
        str_replace_all("[`'\";:]", "") %>%
        str_replace_all("\\s+", " ") %>%
        str_trim() %>%
        na_if("") %>%
        str_to_lower() %>%
        str_to_title()
}

complete_data <- complete_data %>%
    mutate(
        district = clean_district_name(district),
        district = case_when(
            district == "Kota Kinaalu" ~ "Kota Kinabalu",
            district == "Kota Murudu" ~ "Kota Marudu",
            district == "Ranau" ~ "Ranau",   # catches cleaned "Ranau`"
            TRUE ~ district
        )
    )

# Quick check after harmonisation
complete_data %>%
    filter(case != "Control") %>%
    count(district, sort = TRUE)

# -------------------------------------------------------------------------
# 12. Read district coordinate file and harmonise district names there too
#
# Attached file columns:
#   site_id     = district name
#   location_x  = longitude
#   location_y  = latitude
# -------------------------------------------------------------------------

district_coords <- read_csv("map_data_updated.csv", show_col_types = FALSE) %>%
    transmute(
        district = clean_district_name(site_id),
        district_long = as.numeric(location_x),
        district_lat = as.numeric(location_y)
    ) %>%
    group_by(district) %>%
    summarise(
        district_long = dplyr::first(na.omit(district_long), default = NA_real_),
        district_lat = dplyr::first(na.omit(district_lat), default = NA_real_),
        .groups = "drop"
    )

# Optional: inspect which complete_data districts still do not match the district file
complete_data %>%
    filter(case != "Control") %>%
    distinct(district) %>%
    anti_join(district_coords, by = "district")

# -------------------------------------------------------------------------
# 13. Add a coordinate source column
#
# Logic:
#   - if sample already has long AND lat, mark as "GIS/sample"
#   - if one/both are missing but district coordinates can fill them, mark as "District"
#   - if still missing after that, mark as NA
#
# This does NOT overwrite existing sample-level coordinates.
# -------------------------------------------------------------------------

complete_data <- complete_data %>%
    mutate(
        long = suppressWarnings(as.numeric(long)),
        lat = suppressWarnings(as.numeric(lat)),
        coord_source = case_when(
            !is.na(long) & !is.na(lat) ~ "GIS/sample",
            TRUE ~ NA_character_
        )
    ) %>%
    left_join(district_coords, by = "district", na_matches = "never") %>%
    mutate(
        long = coalesce(long, district_long),
        lat = coalesce(lat, district_lat),
        coord_source = case_when(
            coord_source == "GIS/sample" ~ coord_source,
            is.na(coord_source) & !is.na(district_long) & !is.na(district_lat) ~ "District",
            TRUE ~ coord_source
        )
    ) %>%
    select(-district_long, -district_lat)

# -------------------------------------------------------------------------
# 14. Summary
# -------------------------------------------------------------------------

complete_data %>%
    filter(case != "Control") %>%
    summarise(
        n_case_samples = n(),
        n_missing_district = sum(is.na(district)),
        n_missing_long = sum(is.na(long)),
        n_missing_lat = sum(is.na(lat)),
        n_gis_sample_coords = sum(coord_source == "GIS/sample", na.rm = TRUE),
        n_district_coords = sum(coord_source == "District", na.rm = TRUE),
        n_missing_coord_source = sum(is.na(coord_source))
    )

# Breakdown of districts after harmonisation
complete_data %>%
    filter(case != "Control") %>%
    count(district, sort = TRUE)

# Rows still missing coordinates after district fill
complete_data %>%
    filter(case != "Control", is.na(long) | is.na(lat)) %>%
    select(Sample, district, long, lat, coord_source, ethnicity, sevemal, parasitemia)

# Districts present in your data but absent from the district coordinate file
complete_data %>%
    filter(case != "Control") %>%
    distinct(district) %>%
    anti_join(district_coords, by = "district")


# -------------------------------------------------------------------------
# 15. Rescue missing enrolment dates from Sabah master
#
# Goal:
#   Fill enroldate in complete_data only when:
#   - enroldate is currently missing in complete_data, and
#   - datenrol is present in Sabah master
#
# Logic:
#   keep existing enroldate if present
#   otherwise use Sabah master datenrol matched by Sample
# -------------------------------------------------------------------------

# Helper to parse mixed Excel / character / datetime date fields safely
parse_mixed_datetime <- function(x) {
    case_when(
        is.na(x) ~ as.POSIXct(NA),
        inherits(x, c("POSIXct", "POSIXt")) ~ as.POSIXct(x),
        inherits(x, "Date") ~ as.POSIXct(x),
        is.numeric(x) ~ as.POSIXct(as.Date(as.numeric(x), origin = "1899-12-30")),
        is.character(x) ~ suppressWarnings(as.POSIXct(x)),
        TRUE ~ as.POSIXct(NA)
    )
}

# Sample -> datenrol lookup from Sabah master
sabahan_date_lookup <- read_xlsx("Sabah_MASTER_patientsummary_22.2.23.xlsx") %>%
    clean_names() %>%
    transmute(
        Sample = str_to_upper(clean_missing_string(code)),
        enroldate_sabah = parse_mixed_datetime(datenrol)
    ) %>%
    filter(!is.na(Sample)) %>%
    group_by(Sample) %>%
    summarise(
        enroldate_sabah = dplyr::first(na.omit(enroldate_sabah), default = as.POSIXct(NA)),
        .groups = "drop"
    )

# Fill only missing enroldate values
complete_data <- complete_data %>%
    mutate(enroldate = parse_mixed_datetime(enroldate)) %>%
    left_join(sabahan_date_lookup, by = "Sample", na_matches = "never") %>%
    mutate(
        enroldate = coalesce(enroldate, enroldate_sabah)
    ) %>%
    select(-enroldate_sabah)

# -------------------------------------------------------------------------
# 16. Quick summary of date completeness after rescue
# -------------------------------------------------------------------------
complete_data %>%
    filter(case != "Control") %>%
    summarise(
        n_case_samples = n(),
        n_missing_enroldate = sum(is.na(enroldate)),
        prop_missing_enroldate = round(mean(is.na(enroldate)), 3)
    )

# Optional: inspect remaining samples still missing date
complete_data %>%
    filter(case != "Control", is.na(enroldate)) %>%
    select(Sample, district, long, lat, ethnicity, sevemal, parasitemia)

complete_data %>%
    filter(case != "Control") %>%
    write_tsv("gwas_metadata_extended.tsv")
