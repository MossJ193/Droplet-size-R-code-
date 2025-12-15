#load packages 
library(tidyverse)
library(dplyr)
#load excel file
R_dropletsize <- read.csv("Q:\\Bitbucket\\Jack Moss\\R_droplet_size\\Droplet_size_R.csv")

#add spread factor: this will change wither different surfaces 
Spread_factor <- 0.55

#sort largest to smallest !!! put '-' infront to get the droplet size ordered from largest to smallest 
R_dropletsize_order <- R_dropletsize[order(-R_dropletsize$'area.mm2'),]

#convert mm2 to um2 
R_dropletsize_order$area.um2 <- R_dropletsize_order$area.mm2*1e6

# calculate stain diameter:
R_dropletsize_order$stain_diameter<- 2*sqrt(R_dropletsize_order$area.um2/pi)

#calculate true diameter 
R_dropletsize_order$true_diameter <- R_dropletsize_order$stain_diameter*Spread_factor

#droplet volume 
R_dropletsize_order$droplet_volume.um3<- 1/6*pi*R_dropletsize_order$true_diameter^3

#total volume. sum of all droplets 
total_volume<-sum(R_dropletsize_order$droplet_volume.um3)

#proportion of total volume
R_dropletsize_order$proportion<-(R_dropletsize_order$droplet_volume.um3*100/total_volume)

options(scipen = 999)  # Prevent scientific notation globally

#cumulative proportion !!! need to inverse this
R_dropletsize_order$cumulative<-rev(cumsum(rev(R_dropletsize_order$proportion)))



##calculate VMD
R_dropletsize_order <- R_dropletsize_order[order(R_dropletsize_order$true_diameter), ]

# Ensure numeric
R_dropletsize_order$cumulative    <- as.numeric(R_dropletsize_order$cumulative)
R_dropletsize_order$true_diameter <- as.numeric(R_dropletsize_order$true_diameter)

# Pick target automatically based on scale
rng <- range(R_dropletsize_order$cumulative, na.rm = TRUE)
target <- if (rng[2] <= 1.5) {
  0.5
} else if (rng[2] <= 100) {
  50
} else {
  0.5 * max(R_dropletsize_order$cumulative, na.rm = TRUE)
}

# First index where cumulative crosses target
idx_high <- which(R_dropletsize_order$cumulative >= target)[1]

if (is.na(idx_high)) {
  stop(paste0(
    "Cumulative never reaches the target (", target, "). ",
    "Check scale (fraction/percent/raw) and that cumulative increases with diameter."
  ))
}

if (idx_high == 1) {
  # No lower neighbor ⇒ no interpolation
  VMD_interp <- R_dropletsize_order$true_diameter[idx_high]
} else {
  idx_low   <- idx_high - 1
  cum_low   <- R_dropletsize_order$cumulative[idx_low]
  cum_high  <- R_dropletsize_order$cumulative[idx_high]
  diam_low  <- R_dropletsize_order$true_diameter[idx_low]
  diam_high <- R_dropletsize_order$true_diameter[idx_high]
  
  # Fallback if interpolation isn’t possible
  if (!is.finite(cum_low) || !is.finite(cum_high) || cum_high == cum_low ||
      !is.finite(diam_low) || !is.finite(diam_high)) {
    VMD_interp <- R_dropletsize_order$true_diameter[idx_high]
  } else {
    frac <- (target - cum_low) / (cum_high - cum_low)
    VMD_interp <- diam_low + frac * (diam_high - diam_low)
  }
}

VMD_interp


###

# Interpolated DVp (p is the volume fraction: 0.1 => DV0.1, 0.9 => DV0.9)
compute_dv_percentile <- function(df,
                                  p = 0.5,
                                  diam_col = "true_diameter",
                                  cum_col = "cumulative") {
  stopifnot(p >= 0 && p <= 1)
  
  # Ensure numeric and sort by diameter
  df[[cum_col]]  <- as.numeric(df[[cum_col]])
  df[[diam_col]] <- as.numeric(df[[diam_col]])
  df <- df[order(df[[diam_col]]), ]
  
  # Determine target based on scale of cumulative
  rng <- range(df[[cum_col]], na.rm = TRUE)
  target <- if (rng[2] <= 1.5) {
    # cumulative is fraction [0,1]
    p
  } else if (rng[2] <= 100) {
    # cumulative is percent [0,100]
    100 * p
  } else {
    # cumulative is raw cumulative volume
    p * max(df[[cum_col]], na.rm = TRUE)
  }
  
  # First index where cumulative >= target
  idx_high <- which(df[[cum_col]] >= target)[1]
  
  # If it never crosses, return NA with a message
  if (is.na(idx_high)) {
    warning(paste0("Cumulative never reaches target ", signif(target, 6),
                   " for p=", p, ". Returning NA."))
    return(NA_real_)
  }
  
  # If crossing is the first row, no lower point to interpolate
  if (idx_high == 1) {
    return(df[[diam_col]][idx_high])
  }
  
  # Interpolate between idx_low and idx_high
  idx_low  <- idx_high - 1
  cum_low  <- df[[cum_col]][idx_low]
  cum_high <- df[[cum_col]][idx_high]
  d_low    <- df[[diam_col]][idx_low]
  d_high   <- df[[diam_col]][idx_high]
  
  # Fallback if interpolation isn’t possible
  if (!is.finite(cum_low) || !is.finite(cum_high) ||
      !is.finite(d_low) || !is.finite(d_high) ||
      cum_high == cum_low) {
    return(df[[diam_col]][idx_high])
  }
  
  # Linear interpolation on cumulative vs diameter
  frac <- (target - cum_low) / (cum_high - cum_low)
  dvp  <- d_low + frac * (d_high - d_low)
  as.numeric(dvp)
}

#dv.9

# Sort by true diameter (important)
R_dropletsize_order <- R_dropletsize_order[order(R_dropletsize_order$true_diameter), ]

# Ensure numeric
R_dropletsize_order$cumulative    <- as.numeric(R_dropletsize_order$cumulative)
R_dropletsize_order$true_diameter <- as.numeric(R_dropletsize_order$true_diameter)

# Pick 90% target automatically based on scale
rng <- range(R_dropletsize_order$cumulative, na.rm = TRUE)
target <- if (rng[2] <= 1.5) {
  0.9                     # fraction [0,1]
} else if (rng[2] <= 100) {
  90                      # percent [0,100]
} else {
  0.9 * max(R_dropletsize_order$cumulative, na.rm = TRUE)  # raw cumulative volume
}

# First index where cumulative crosses target
idx_high <- which(R_dropletsize_order$cumulative >= target)[1]

if (is.na(idx_high)) {
  stop(paste0(
    "Cumulative never reaches the target (", target, "). ",
    "Check scale (fraction/percent/raw) and that cumulative increases with diameter."
  ))
}

if (idx_high == 1) {
  DV0.9_interp <- R_dropletsize_order$true_diameter[idx_high]
} else {
  idx_low   <- idx_high - 1
  cum_low   <- R_dropletsize_order$cumulative[idx_low]
  cum_high  <- R_dropletsize_order$cumulative[idx_high]
  diam_low  <- R_dropletsize_order$true_diameter[idx_low]
  diam_high <- R_dropletsize_order$true_diameter[idx_high]
  
  if (!is.finite(cum_low) || !is.finite(cum_high) || cum_high == cum_low ||
      !is.finite(diam_low) || !is.finite(diam_high)) {
    DV0.9_interp <- R_dropletsize_order$true_diameter[idx_high]
  } else {
    frac <- (target - cum_low) / (cum_high - cum_low)
    DV0.9_interp <- diam_low + frac * (diam_high - diam_low)
  }
}

DV0.9_interp

##dv.1 

# Sort by true diameter (important)
R_dropletsize_order <- R_dropletsize_order[order(R_dropletsize_order$true_diameter), ]

# Ensure numeric
R_dropletsize_order$cumulative    <- as.numeric(R_dropletsize_order$cumulative)
R_dropletsize_order$true_diameter <- as.numeric(R_dropletsize_order$true_diameter)

# Pick 10% target automatically based on scale
rng <- range(R_dropletsize_order$cumulative, na.rm = TRUE)
target <- if (rng[2] <= 1.5) {
  0.1
} else if (rng[2] <= 100) {
  10
} else {
  0.1 * max(R_dropletsize_order$cumulative, na.rm = TRUE)
}

# First index where cumulative crosses target
idx_high <- which(R_dropletsize_order$cumulative >= target)[1]

if (is.na(idx_high)) {
  stop(paste0(
    "Cumulative never reaches the target (", target, "). ",
    "Check scale (fraction/percent/raw) and that cumulative increases with diameter."
  ))
}

if (idx_high == 1) {
  DV0.1_interp <- R_dropletsize_order$true_diameter[idx_high]
} else {
  idx_low   <- idx_high - 1
  cum_low   <- R_dropletsize_order$cumulative[idx_low]
  cum_high  <- R_dropletsize_order$cumulative[idx_high]
  diam_low  <- R_dropletsize_order$true_diameter[idx_low]
  diam_high <- R_dropletsize_order$true_diameter[idx_high]
  
  if (!is.finite(cum_low) || !is.finite(cum_high) || cum_high == cum_low ||
      !is.finite(diam_low) || !is.finite(diam_high)) {
    DV0.1_interp <- R_dropletsize_order$true_diameter[idx_high]
  } else {
    frac <- (target - cum_low) / (cum_high - cum_low)
    DV0.1_interp <- diam_low + frac * (diam_high - diam_low)
  }
}

