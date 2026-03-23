library(sf)
library(terra)
library(dplyr)
library(randomForest)
library(caret)
library(soilDB)
library(ggplot2)
library(Metrics)

## define bounding box Longitude_left, Latitude_bottom, Longitude_right, Latitude_top
bbox <- c(-88.185133, 42.164949, -88.178298, 42.167960)

# getting data from SDA
mapunit_geom_by_ll_bbox <- function(bbox) {
  # parse bbox
  bbox.text <- paste(bbox, collapse = ",")
  # parse URL
  u <- paste0("http://sdmdataaccess.nrcs.usda.gov/Spatial/SDMNAD83Geographic.wfs?Service=WFS&Version=1.0.0&Request=GetFeature&Typename=MapunitPoly&BBOX=", bbox.text)
  #get a temp location to save the file
  tf <- tempfile(fileext = ".gml")
  download.file(url = u, destfile = tf, quiet = FALSE)
  # layername for later
  st_read(tf, layer = "mapunitpoly", stringsAsFactors = FALSE)
}

grigsby_data <- function(bbox) {
  ## Download soil data by geometry using the function "mapunit_geom_by_ll_bbox"
  soil_data <- mapunit_geom_by_ll_bbox(bbox)
  #set crs
  st_crs(soil_data) <- 4326
  soil_data <- st_as_sf(soil_data, sf_column_name = "multiPolygon")
  # follow-up by retrieving corresponding map unit data from SDA
  in.statement <- format_SQL_in_statement(unique(soil_data$mukey))
  q <- paste(
    "SELECT mukey, hzdept_r, hzdepb_r, sandtotal_r, silttotal_r, claytotal_r, om_r, ph1to1h2o_r,
            dbovendry_r AS bulk_density_r, cec7_r AS cec_r, awc_r
     FROM component
     INNER JOIN chorizon ON component.cokey = chorizon.cokey
     WHERE mukey IN ", in.statement, sep = "")
  
  res <- SDA_query(q)
  
  bounding <- st_as_sfc(st_bbox(soil_data))
  grid_points <- st_make_grid(bounding, cellsize = 0.0005, what = "centers")
  grid_df <- st_as_sf(data.frame(geometry = grid_points), crs = st_crs(soil_data))
  
  buffer <- st_buffer(soil_data, dist = 1e-07)
  grid_soil <- st_join(grid_df, buffer, join = st_intersects)
  
  grid_soil$mukey <- as.character(grid_soil$mukey)
  res$mukey <- as.character(res$mukey)
  # Left join soil properites and boundings
  gridded <- left_join(grid_soil, res, by = "mukey")
  
  cmeansOM <- gridded %>%
    filter(hzdept_r < 30) %>%
    mutate(thickness = pmin(30, hzdepb_r) - hzdept_r) %>%
    group_by(geometry) %>%
    summarise(
      clay = weighted.mean(claytotal_r, thickness, na.rm = TRUE),
      silt = weighted.mean(silttotal_r, thickness, na.rm = TRUE),
      sand = weighted.mean(sandtotal_r, thickness, na.rm = TRUE),
      ph = weighted.mean(ph1to1h2o_r, thickness, na.rm = TRUE),
      om = weighted.mean(om_r, thickness, na.rm = TRUE),
      bulk_density = weighted.mean(bulk_density_r, thickness, na.rm = TRUE),
      cec = weighted.mean(cec_r, thickness, na.rm = TRUE),
      awc = weighted.mean(awc_r, thickness, na.rm = TRUE),
      mukey = first(mukey),
      .groups = "drop"s
    ) -> cmeansOM
  cmeansOM <- st_sf(cmeansOM)  # Explicitly restore sf structure
  cmeansOM <- distinct(cmeansOM, geometry, .keep_all = TRUE)
  
  return(cmeansOM)
}

b <- grigsby_data(bbox)
b <- b %>% st_make_valid()

xmin <- -88.185133
xmax <- -88.178298
ymin <- 42.164949
ymax <- 42.167960
xmid <- (xmin + xmax) / 2

train_complete <- st_as_sfc(st_bbox(c(xmin = xmin, xmax = xmid, ymin = ymin, ymax = ymax), crs = st_crs(b)))
test_complete  <- st_as_sfc(st_bbox(c(xmin = xmid, xmax = xmax, ymin = ymin, ymax = ymax), crs = st_crs(b)))

split_test_train <- st_intersects(b, test_complete, sparse = FALSE)[, 1]
test_resp  <- b[split_test_train, ]
train_resp <- b[!split_test_train, ]

#training <- train_resp %>% 
#  st_make_valid() %>%
#  group_by(geometry) %>%
#  slice(1) %>%
#  st_drop_geometry() %>%
#  na.omit()

#testing <- test_resp %>%
#  st_make_valid() %>%
#  group_by(geometry) %>%
#  slice(1) %>%
#  st_drop_geometry() %>%
#  na.omit()
training <- train_resp %>% st_drop_geometry() %>% na.omit()
testing  <- test_resp %>% st_drop_geometry() %>% na.omit()


training <- training %>% mutate( log_om = log1p(om), log_bulk_density = log1p(bulk_density), log_cec = log1p(cec), log_awc = log1p(awc) )

testing <- testing %>% mutate( log_bulk_density = log1p(bulk_density), log_cec = log1p(cec), log_awc = log1p(awc))
training
# Linear model
OM.lm.EXP <- lm(log_om ~ clay + silt + sand + ph + log_bulk_density + log_cec + log_awc, data = training)
lm.pred.om <- predict(OM.lm.EXP, newdata = testing)
lm.pred.OM <- expm1(lm.pred.om)
OM.lm.EXP

print("Lin Test RMSE")
print(rmse(testing$om, lm.pred.OM))
print("Lin Rsqrd") 
print(R2(lm.pred.OM, testing$om))

# Random forest 
OM.RF.EXP <- randomForest(log_om ~ clay + silt + sand + ph + log_bulk_density + log_cec + log_awc, data = training, ntree = 500, importance = TRUE)
OM.RF.EXP

RF.pred.om <- predict(OM.RF.EXP, newdata = testing)
RF.pred.OM <- expm1(RF.pred.om)

rmse_val <- rmse(testing$om, RF.pred.OM)
r2_val <- R2(RF.pred.OM, testing$om)

print("RF Test RMSE")
print(rmse_val)
print("RM Rsqrd")
print(r2_val)
importance(OM.RF.EXP)


RF.pred.om <- predict(OM.RF.EXP, newdata = testing)  
RF.pred.OM <- expm1(RF.pred.om)

ggplot(data = testing, aes(x = om, y = RF.pred.OM)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, color = "blue") +
  labs(x = "Observed Organic Matter", y = "Predicted Organic Matter", title = "Prediction vs Observed OM in Grigsby Prarie, IL") +
  theme_minimal()

testing_unique <- testing %>%
  distinct(clay, silt, sand, ph, log_bulk_density, log_cec, log_awc, .keep_all = TRUE)
cat("Original nrows:", nrow(testing), "\n")
cat("Unique nrows:", nrow(testing_unique), "\n")
RF.pred.om <- predict(OM.RF.EXP, newdata = testing_unique)  
RF.pred.OM <- expm1(RF.pred.om)

# Evaluate if you like:
rmse_val <- rmse(testing_unique$om, RF.pred.OM)
r2_val <- R2(RF.pred.OM, testing_unique$om)
print(rmse_val)
print(r2_val)

testing_grouped <- testing %>%
  group_by(clay, silt, sand, ph, log_bulk_density, log_cec, log_awc) %>%
  summarise(om = mean(om), .groups = "drop")

testing_grouped$pred_log <- predict(OM.RF.EXP, newdata = testing_grouped)
testing_grouped$pred_om <- expm1(testing_grouped$pred_log)

rmse(testing_grouped$om, testing_grouped$pred_om)
R2(testing_grouped$pred_om, testing_grouped$om)

# Full test RMSE and R²
rmse(testing$om, expm1(predict(OM.RF.EXP, newdata = testing)))
R2(expm1(predict(OM.RF.EXP, newdata = testing)), testing$om)

# Then analyze performance over unique combinations:
testing_unique <- testing %>%
  distinct(clay, silt, sand, ph, log_bulk_density, log_cec, log_awc, .keep_all = TRUE)
rmse(testing_unique$om, expm1(predict(OM.RF.EXP, newdata = testing_unique)))




