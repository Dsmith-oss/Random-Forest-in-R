library(sf)
library(terra)
library(dplyr)
library(randomForest)
library(caret)
library(soilDB)
library(ggplot2)
library(Metrics)

bbox <- c(-88.185133, 42.164949, -88.178298, 42.167960)

bbox.text <- paste(bbox, collapse = ",")
u <- paste0("http://sdmdataaccess.nrcs.usda.gov/Spatial/SDMNAD83Geographic.wfs?Service=WFS&Version=1.0.0&Request=GetFeature&Typename=MapunitPoly&BBOX=", bbox.text)

tf <- tempfile(fileext = ".gml")
download.file(url = u, destfile = tf, quiet = FALSE)
print(paste("Temporary file path:", tf))

soil_data_sf <- st_read(tf, layer = "mapunitpoly", stringsAsFactors = FALSE)

st_crs(soil_data_sf) <- 4326

in.statement <- format_SQL_in_statement(unique(soil_data_sf$mukey))
q <- paste(
  "SELECT mukey, hzdept_r, hzdepb_r, sandtotal_r, silttotal_r, claytotal_r, om_r, ph1to1h2o_r,
          dbovendry_r AS bulk_density_r, cec7_r AS cec_r, awc_r
   FROM component
   INNER JOIN chorizon ON component.cokey = chorizon.cokey
   WHERE mukey IN ", in.statement, sep = "")
res <- SDA_query(q)
res$mukey <- as.character(res$mukey)

soil_data_sf$mukey <- as.character(soil_data_sf$mukey)
soil_data_joined <- left_join(soil_data_sf, res, by = "mukey")

soil_model_filtered <- filter(soil_data_joined, hzdept_r < 30)

soil_model_filtered$thickness <- pmin(30, soil_model_filtered$hzdepb_r) - soil_model_filtered$hzdept_r

soil_model_grouped <- group_by(soil_model_filtered, mukey)
soil_model_grouped
soil_model_summarised <- summarise(
  soil_model_grouped,
  clay = weighted.mean(claytotal_r, thickness, na.rm = TRUE),
  silt = weighted.mean(silttotal_r, thickness, na.rm = TRUE),
  sand = weighted.mean(sandtotal_r, thickness, na.rm = TRUE),
  ph = weighted.mean(ph1to1h2o_r, thickness, na.rm = TRUE),
  om = weighted.mean(om_r, thickness, na.rm = TRUE),
  bulk_density = weighted.mean(bulk_density_r, thickness, na.rm = TRUE),
  cec = weighted.mean(cec_r, thickness, na.rm = TRUE),
  awc = weighted.mean(awc_r, thickness, na.rm = TRUE),
  mukey = first(mukey),
  .groups = "drop"
)%>%
  st_as_sf()
# After summarization, check if the geometry is valid
print("Checking geometry after summarization")
print(st_geometry(soil_model_summarised))  # This should show the geometry if it's still valid

# Try converting the summary back to sf and make it valid
#soil_model_data <- st_as_sf(soil_model_summarised)  # Attempt to convert back to sf
#soil_model_data <- st_make_valid(soil_model_data)  # Ensure the geometry is valid

# Verify the result
#print("Final SF object")
#print(soil_model_data)  # Check the resulting sf object

soil_model_data <- st_as_sf(soil_model_summarised)
soil_model_data <- st_make_valid(soil_model_data)

xmin <- -88.185133
xmax <- -88.178298
ymin <- 42.164949
ymax <- 42.167960
xmid <- (xmin + xmax) / 2

bbox_train <- st_as_sfc(st_bbox(c(xmin = xmin, xmax = xmid, ymin = ymin, ymax = ymax), crs = st_crs(soil_model_data)))
bbox_test  <- st_as_sfc(st_bbox(c(xmin = xmid, xmax = xmax, ymin = ymin, ymax = ymax), crs = st_crs(soil_model_data)))

in_test <- st_intersects(soil_model_data, bbox_test, sparse = FALSE)[, 1]
test_data  <- soil_model_data[in_test, ]
train_data <- soil_model_data[!in_test, ]

train_df <- st_drop_geometry(train_data)
test_df <- st_drop_geometry(test_data)

train_df <- na.omit(train_df)
test_df <- na.omit(test_df)

train_df$log_om <- log1p(train_df$om)
train_df$log_bulk_density <- log1p(train_df$bulk_density)
train_df$log_cec <- log1p(train_df$cec)
train_df$log_awc <- log1p(train_df$awc)

test_df$log_bulk_density <- log1p(test_df$bulk_density)
test_df$log_cec <- log1p(test_df$cec)
test_df$log_awc <- log1p(test_df$awc)

OM.lm.EXP <- lm(log_om ~ clay + silt + sand + ph + log_bulk_density + log_cec + log_awc, data = train_df)
lm.pred.om <- predict(OM.lm.EXP, newdata = test_df)
lm.pred.OM <- expm1(lm.pred.om)

OM.RF.EXP <- randomForest(
  log_om ~ clay + silt + sand + ph + log_bulk_density + log_cec + log_awc, data = train_df, ntree = 500, importance = TRUE
)
RF.pred.om <- predict(OM.RF.EXP, newdata = test_df)
RF.pred.OM <- expm1(RF.pred.om)

print("Lin Test RMSE")
print(rmse(test_df$om, lm.pred.OM))
print("Lin Rsqrd") 
print(R2(lm.pred.OM, test_df$om))

print("RF Test RMSE")
print(rmse(test_df$om, RF.pred.OM))
print("RM Rsqrd")
print(R2(RF.pred.OM, test_df$om))

ggplot(data = test_df, aes(x = om, y = RF.pred.OM)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, color = "blue") +
  labs(x = "Observed Organic Matter", y = "Predicted Organic Matter", title = "Random Forest: Predicted in Grigsby Prairie, IL") +
  theme_minimal()
