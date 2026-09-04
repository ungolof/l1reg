# - Data sourcing

# - 1) Reconsider the data, and construct source data including only countries with complete time series of data
# - 2) Construct four different source datasets, excluding the target one

library(HMDHFDplus)
username <- "XXXX"
password <- "XXXX"

# - List countries
europe <- c("AUT","BEL","CHE","CZE","DNK","ESP","FIN","FRATNP","GBR_NP", "HUN","ITA",'LUX', "NLD","NOR","POL","PRT","SWE")

year_ranges <- list(
  AUT = c(1961, 2019),
  BEL = c(1961, 2019),
  CHE = c(1961, 2019),
  CZE = c(1961, 2019),
  DNK = c(1961, 2019),
  ESP = c(1961, 2019),
  FIN = c(1961, 2019),
  FRATNP = c(1961, 2019),
  GBR_NP = c(1961, 2019),
  HUN = c(1961, 2019),
  ITA = c(1961, 2019),
  LUX = c(1961, 2019),
  NLD = c(1961, 2019),
  NOR = c(1961, 2019),
  POL = c(1961, 2019),
  PRT = c(1961, 2019),
  SWE = c(1961, 2019)
)

age_range <- c(60,95)

Dm_list <- list()
Em_list <- list()
Df_list <- list()
Ef_list <- list()

for (ctry in europe) {https://github.com/ungolof/l1reg/blob/main/DataSource.R
  
  cat("Downloading", ctry, "\n")
  
  # Deaths
  D <- readHMDweb(
    CNTRY = ctry,
    item = "Deaths_1x1",
    username = username,
    password = password
  )
  
  # Exposures
  E <- readHMDweb(
    CNTRY = ctry,
    item = "Exposures_1x1",
    username = username,
    password = password
  )
  
  # Keep relevant columns
  Df <- D[, c("Year", "Age", "Female")]
  Ef <- E[, c("Year", "Age", "Female")]
  Dm <- D[, c("Year", "Age", "Male")]
  Em <- E[, c("Year", "Age", "Male")]
  
  Dm_sub <- subset(
    Dm,
    Age  >= age_range[1] & Age <= age_range[2] &
      Year >= year_ranges[[ctry]][1] & Year <= year_ranges[[ctry]][2]
  )
  
  Df_sub <- subset(
    Df,
    Age  >= age_range[1] & Age <= age_range[2] &
      Year >= year_ranges[[ctry]][1] & Year <= year_ranges[[ctry]][2]
  )
  
  # restrict exposures
  Em_sub <- subset(
    Em,
    Age  >= age_range[1] & Age <= age_range[2] &
      Year >= year_ranges[[ctry]][1] & Year <= year_ranges[[ctry]][2]
  )
  
  Ef_sub <- subset(
    Ef,
    Age  >= age_range[1] & Age <= age_range[2] &
      Year >= year_ranges[[ctry]][1] & Year <= year_ranges[[ctry]][2]
  )
  
  # create matrices
  Dm_list[[ctry]] <- xtabs(Male ~ Age + Year, data = Dm_sub)
  Em_list[[ctry]] <- xtabs(Male ~ Age + Year, data = Em_sub)
  Df_list[[ctry]] <- xtabs(Female ~ Age + Year, data = Df_sub)
  Ef_list[[ctry]] <- xtabs(Female ~ Age + Year, data = Ef_sub)
  
}


## - Define age grid and all observed years
ages <- rownames(Dm_list[[1]])
all_years <- sort(unique(unlist(lapply(Dm_list, colnames))))

## - Initialise European aggregates
Dm_EU <- matrix(0, nrow = length(ages), ncol = length(all_years), dimnames = list(ages, all_years))
Em_EU <- Dm_EU
Df_EU <- matrix(0, nrow = length(ages), ncol = length(all_years), dimnames = list(ages, all_years))
Ef_EU <- Df_EU

## - Aggregate deaths and exposures correctly
for(y in all_years){
  for (ctry in names(Dm_list)) {
    if (y %in% colnames(Dm_list[[ctry]])) {
      Dm_EU[, y] <- Dm_EU[, y] + Dm_list[[ctry]][, y]
      Em_EU[, y] <- Em_EU[, y] + Em_list[[ctry]][, y]
      Df_EU[, y] <- Df_EU[, y] + Df_list[[ctry]][, y]
      Ef_EU[, y] <- Ef_EU[, y] + Ef_list[[ctry]][, y]
    }
  }
}

