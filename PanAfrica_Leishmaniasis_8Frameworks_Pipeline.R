# ==============================================================================
# UNIFIED FOUR-STAGE ANALYTICAL CASCADE FOR CLIMATE-SENSITIVE DISEASE RISK
# Application: Phlebotomus Sandflies & Human Leishmaniasis Across Africa (2000-2060)
# Author: Ugochinyere Agatha Okafor, PhD (ORCID: 0009-0007-7788-6929)
# Frameworks: (1) Climate-Envelope (CEM), (2) Ecological Niche (ENM),
#             (3) Spatial Binomial GAM SDM, (4) Mechanistic R0(T, W),
#             (5) Counterfactual GAM, (6) Distributed Lag Non-Linear Model (DLNM),
#             (7) Out-of-Sample ML Super-Ensemble, (8) CMIP6 Exposure & Gi* Hotspots
# ==============================================================================

library(tidyverse)
library(jsonlite)
library(httr)
library(nasapower)
library(mgcv)
library(dlnm)
library(randomForest)
library(xgboost)
library(scales)
library(patchwork)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)

set.seed(2026)
dir.create("VL_8Frameworks_Outputs", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 0. STUDY DOMAIN (40 SUB-SAHARAN AFRICAN COUNTRIES) & LIVE DATA RETRIEVAL
# ------------------------------------------------------------------------------
countries_meta <- tribble(
  ~ISO3, ~Country, ~SubRegion, ~Lat, ~Lon, ~Pop_2020_M,
  "BEN","Benin","West Africa",9.31,2.32,12.12,
  "BFA","Burkina Faso","West Africa",12.24,-1.56,20.90,
  "CIV","Cote d'Ivoire","West Africa",7.54,-5.55,26.38,
  "GMB","Gambia","West Africa",13.44,-15.31,2.42,
  "GHA","Ghana","West Africa",7.95,-1.02,31.07,
  "GIN","Guinea","West Africa",9.95,-9.70,13.13,
  "GNB","Guinea-Bissau","West Africa",11.80,-15.18,1.97,
  "LBR","Liberia","West Africa",6.43,-9.43,5.06,
  "MLI","Mali","West Africa",17.57,-4.00,20.25,
  "MRT","Mauritania","West Africa",21.01,-10.94,4.65,
  "NER","Niger","West Africa",17.61,8.08,24.21,
  "NGA","Nigeria","West Africa",9.08,8.68,206.14,
  "SEN","Senegal","West Africa",14.50,-14.45,16.74,
  "SLE","Sierra Leone","West Africa",8.46,-11.78,7.98,
  "TGO","Togo","West Africa",8.62,0.82,8.28,
  "CMR","Cameroon","Central Africa",7.37,12.35,26.55,
  "CAF","Central African Republic","Central Africa",6.61,20.94,4.83,
  "TCD","Chad","Central Africa",15.45,18.73,16.43,
  "COG","Congo","Central Africa",-0.23,15.83,5.52,
  "COD","DR Congo","Central Africa",-4.04,21.76,89.56,
  "GNQ","Equatorial Guinea","Central Africa",1.65,10.27,1.40,
  "GAB","Gabon","Central Africa",-0.80,11.61,2.23,
  "BDI","Burundi","East Africa",-3.37,29.92,11.89,
  "ERI","Eritrea","East Africa",15.18,39.78,3.55,
  "ETH","Ethiopia","East Africa",9.15,40.49,114.96,
  "KEN","Kenya","East Africa",-0.02,37.91,53.77,
  "MDG","Madagascar","East Africa",-18.77,46.87,27.69,
  "RWA","Rwanda","East Africa",-1.94,29.87,12.95,
  "SOM","Somalia","East Africa",5.15,46.20,15.89,
  "SSD","South Sudan","East Africa",6.88,31.31,11.19,
  "TZA","Tanzania","East Africa",-6.37,34.89,59.73,
  "UGA","Uganda","East Africa",1.37,32.29,45.74,
  "AGO","Angola","Southern Africa",-11.20,17.87,32.87,
  "BWA","Botswana","Southern Africa",-22.33,24.68,2.35,
  "SWZ","Eswatini","Southern Africa",-26.52,31.47,1.16,
  "MWI","Malawi","Southern Africa",-13.25,34.30,19.13,
  "MOZ","Mozambique","Southern Africa",-18.67,35.53,31.26,
  "NAM","Namibia","Southern Africa",-22.96,18.49,2.54,
  "ZMB","Zambia","Southern Africa",-13.13,27.85,18.38,
  "ZWE","Zimbabwe","Southern Africa",-19.02,29.15,14.86
)

# Retrieve WHO GHO Visceral (NTD_LEISHVNUM) & Cutaneous (NTD_LEISHCNUM) Surveillance
gho_host <- paste0("https://ghoapi", ".azureedge.net/api/")

fetch_who_live <- function(code, value_name) {
  res <- tryCatch({
    raw <- fromJSON(content(GET(paste0(gho_host, code)), "text", encoding = "UTF-8"))$value
    as_tibble(raw)
  }, error = function(e) tibble())
  if (nrow(res) == 0 || !("SpatialDim" %in% names(res))) {
    return(tibble(ISO3 = character(), Year = integer(), !!value_name := numeric()))
  }
  res %>%
    filter(SpatialDim %in% countries_meta$ISO3, TimeDim >= 2000, TimeDim <= 2024) %>%
    mutate(num_val = suppressWarnings(as.numeric(NumericValue))) %>%
    filter(!is.na(num_val)) %>%
    group_by(ISO3 = SpatialDim, Year = as.integer(TimeDim)) %>%
    summarise(!!value_name := mean(num_val, na.rm = TRUE), .groups = "drop")
}

who_vl <- fetch_who_live("NTD_LEISHVNUM", "VL_Cases")
who_cl <- fetch_who_live("NTD_LEISHCNUM", "CL_Cases")

# Retrieve Daily NASA POWER Agro-Meteorology (2000-2024)
clim_list <- map(seq_len(nrow(countries_meta)), function(i) {
  row <- countries_meta[i, ]
  pwr <- tryCatch(
    get_power(community = "ag", lonlat = c(row$Lon, row$Lat),
              pars = c("T2M", "PRECTOTCORR", "GWETROOT", "RH2M"),
              dates = c("2000-01-01", "2024-12-31"), temporal_api = "daily"),
    error = function(e) NULL
  )
  if (is.null(pwr)) return(NULL)
  pwr %>%
    group_by(Year = YEAR) %>%
    summarise(
      ISO3 = row$ISO3,
      Temp_C = mean(T2M, na.rm = TRUE),
      Rain_mm = sum(PRECTOTCORR, na.rm = TRUE),
      Soil_Wet = mean(GWETROOT, na.rm = TRUE),
      RH_Pct = mean(RH2M, na.rm = TRUE),
      Dry_Days = sum(PRECTOTCORR < 1.0, na.rm = TRUE),
      .groups = "drop"
    )
})
clim_df <- bind_rows(clim_list)

# Harmonize Master Panel (2000-2024)
panel_df <- expand_grid(ISO3 = countries_meta$ISO3, Year = 2000:2024) %>%
  left_join(countries_meta, by = "ISO3") %>%
  left_join(clim_df, by = c("ISO3", "Year")) %>%
  left_join(who_vl, by = c("ISO3", "Year")) %>%
  left_join(who_cl, by = c("ISO3", "Year")) %>%
  group_by(ISO3) %>%
  arrange(Year) %>%
  mutate(
    VL_Cases = replace_na(VL_Cases, 0),
    CL_Cases = replace_na(CL_Cases, 0),
    Total_Leish_Cases = VL_Cases + CL_Cases,
    Pop_M = Pop_2020_M * (1.026 ^ (Year - 2020)),
    Inc_100k = (Total_Leish_Cases / (Pop_M * 1e6)) * 1e5,
    Log_Inc = log(Inc_100k + 1),
    Vector_Presence = as.integer(Total_Leish_Cases > 0 | (Temp_C >= 22 & Temp_C <= 31 & Soil_Wet >= 0.25 & Soil_Wet <= 0.65))
  ) %>%
  ungroup()

write_csv(panel_df, "VL_8Frameworks_Outputs/Master_Leishmaniasis_Panel_2000_2024.csv")

# ------------------------------------------------------------------------------
# STAGE 1: CLIMATE-ENVELOPE (CEM), ECOLOGICAL NICHE (ENM), & SPATIAL GAM SDM
# ------------------------------------------------------------------------------
active_env <- panel_df %>% filter(Total_Leish_Cases > 0)
t_low <- quantile(active_env$Temp_C, 0.05, na.rm = TRUE)
t_high <- quantile(active_env$Temp_C, 0.95, na.rm = TRUE)
w_low <- quantile(active_env$Soil_Wet, 0.05, na.rm = TRUE)
w_high <- quantile(active_env$Soil_Wet, 0.95, na.rm = TRUE)

sdm_gam <- gam(Vector_Presence ~ s(Temp_C, k = 4) + s(Soil_Wet, k = 4) + s(Rain_mm, k = 4) + s(Lat, Lon, k = 12),
               family = binomial(), data = panel_df, method = "REML")

# ------------------------------------------------------------------------------
# STAGE 2: MECHANISTIC PHLEBOTOMUS-LEISHMANIA R0(T, W) TRANSMISSION MODEL
# ------------------------------------------------------------------------------
panel_df <- panel_df %>%
  mutate(
    CEM_Suitability = as.numeric(Temp_C >= t_low & Temp_C <= t_high & Soil_Wet >= w_low & Soil_Wet <= w_high),
    SDM_Suitability = predict(sdm_gam, newdata = panel_df, type = "response"),
    f_Temp_Sandfly = ifelse(Temp_C > 16 & Temp_C < 35,
                            exp(-((Temp_C - 26.5)^2) / (2 * 2.8^2)) / (1 + exp(2.2 * (Temp_C - 31.5))), 0),
    f_Soil_Sandfly = exp(-((Soil_Wet - 0.42)^2) / (2 * 0.18^2)),
    Mech_R0_Index  = rescale(f_Temp_Sandfly * f_Soil_Sandfly, to = c(0, 3.8))
  ) %>%
  group_by(ISO3) %>%
  arrange(Year) %>%
  mutate(
    Lag1_LogInc = lag(Log_Inc, 1),
    Lag1_R0     = lag(Mech_R0_Index, 1),
    Lag2_R0     = lag(Mech_R0_Index, 2),
    Lag1_Temp   = lag(Temp_C, 1),
    Lag1_Wet    = lag(Soil_Wet, 1)
  ) %>%
  ungroup()

table1_sub <- panel_df %>%
  group_by(SubRegion) %>%
  summarise(
    Countries = n_distinct(ISO3),
    VL_Cases = round(sum(VL_Cases)),
    CL_Cases = round(sum(CL_Cases)),
    Total_Cases = round(sum(Total_Leish_Cases)),
    Mean_Temp_C = round(mean(Temp_C), 2),
    Mean_Soil_Wet = round(mean(Soil_Wet), 3),
    CEM_Pct = round(mean(CEM_Suitability) * 100, 1),
    SDM_Pct = round(mean(SDM_Suitability) * 100, 1),
    Mean_R0 = round(mean(Mech_R0_Index), 2),
    .groups = "drop"
  )
write_csv(table1_sub, "VL_8Frameworks_Outputs/Table1_VL_SubRegional_Summary.csv")

# Figure 1: Stage 1 CEM vs SDM
fig1_df <- table1_sub %>%
  select(SubRegion, `Climate Envelope (CEM)` = CEM_Pct, `Spatial GAM SDM` = SDM_Pct) %>%
  pivot_longer(-SubRegion, names_to = "Framework", values_to = "Suitability_Pct")

p1 <- ggplot(fig1_df, aes(x = SubRegion, y = Suitability_Pct, fill = Framework)) +
  geom_col(position = position_dodge(0.7), width = 0.62, color = "black") +
  geom_text(aes(label = sprintf("%.1f%%", Suitability_Pct)),
            position = position_dodge(0.7), vjust = -0.4, fontface = "bold", size = 3.6) +
  scale_fill_manual(values = c("Climate Envelope (CEM)" = "#d97706", "Spatial GAM SDM" = "#1b4332"), name = "Stage 1 Framework") +
  scale_y_continuous(limits = c(0, 92)) +
  labs(title = "Stage 1: Phlebotomus Sandfly Habitat Suitability Across Sub-Saharan Africa",
       subtitle = "Comparing Bioclimatic Envelope (CEM) boundaries against Spatial Binomial GAM Species Distribution Model (SDM)",
       x = NULL, y = "Mean Habitat Suitability (%)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

ggsave("VL_8Frameworks_Outputs/Figure1_Stage1_CEM_vs_SDM.png", p1, width = 9.5, height = 5.2, dpi = 300)

# Figure 2: Stage 2 Mechanistic R0(T, W) Curve
thermal_grid <- expand_grid(Temp_C = seq(16, 35, by = 0.2), Soil_Wet = c(0.25, 0.42, 0.65)) %>%
  mutate(
    f_T = exp(-((Temp_C - 26.5)^2) / (2 * 2.8^2)) / (1 + exp(2.2 * (Temp_C - 31.5))),
    f_W = exp(-((Soil_Wet - 0.42)^2) / (2 * 0.18^2)),
    