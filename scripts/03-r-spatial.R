# course Advanced Population and Community Ecology (APCE) -  2025
# Spatial analysis in R
# Han Olff nov 2025


#--------------------------01 Set up the environment ----
# clear the working environment
rm(list = ls())
# run the setup script for user-defined functions and Google Sheets authentication
source("/Users/lauracroux/GitHub/APCE2026-spatial-Laura-Croux/scripts/01-setup.R")
# authenticate Google Sheets access
gsheets_auth(email='l.s.croux@student.rug.nl')  # change in your own email address
# set the working directory where your GIS data are located
setwd("/Users/lauracroux/Documents/Master EE/APCE/APCE2026GIS")

# restore the libraries of the project 
renv::restore()

# load the different libraries
library(terra)       # for working with raster data (although it also deals with vector data)
library(tidyterra)   # for adding terra objects to ggplot
library(ggspatial)  # for scale bars
library(sf)          # for vector data objects
library(tidyverse)   # ggplot, dplyr etc
library(scales)      # for oob (out of bounds) scale
library(ggnewscale) # for using multiple color fill scales in ggplot
library(patchwork)  # for combining multiple ggplots in one panel plot

# load the vector data for the Serengeti ecosystem
sf::st_layers("./2022_protected_areas/protected_areas.gpkg") # show which layers are in the geopackage
protected_areas<-terra::vect("./2022_protected_areas/protected_areas.gpkg",
                             layer="protected_areas_2022") # read protected area boundaries)

sf::st_layers("./2022_rivers/rivers_hydrosheds.gpkg")
rivers<-terra::vect("./2022_rivers/rivers_hydrosheds.gpkg",
                    layer="rivers_hydrosheds")
map1 <- ggplot() +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=1, col="black")
map1 +
  tidyterra::geom_spatvector(data=rivers,
                           col="blue",linewidth=0.5) 

sf::st_layers("./lakes/lakes.gpkg")
lakes<-terra::vect("./lakes/lakes.gpkg",
                   layer="lakes")  
map1 +
  tidyterra::geom_spatvector(data=lakes,
                           fill="lightblue",linewidth=0.5)

                           

# read your study area !! check if this matches indeed the name of your area
studyarea1<-terra::vect("./_MyData/aoi1/laura-croux-aoi1")
studyarea2<-terra::vect("./_MyData/aoi2/laura-croux-aoi2")
studyarea1_utm <- terra::project(studyarea1, terra::crs("EPSG:32736")) # project to UTM zone 36S
studyarea2_utm <- terra::project(studyarea2, terra::crs("EPSG:32736")) # project to UTM zone 36S
saExt1 <- terra::ext(studyarea1_utm)
saExt2 <- terra::ext(studyarea2_utm)
xlimits1 <- c(terra::xmin(saExt1), terra::xmax(saExt1))
ylimits1 <- c(terra::ymin(saExt1), terra::ymax(saExt1))
xlimits2 <- c(terra::xmin(saExt2), terra::xmax(saExt2))
ylimits2 <- c(terra::ymin(saExt2), terra::ymax(saExt2))

# load the raster data for the whole ecosystem
woodybiom_aoi1<-terra::rast("./2016_WoodyVegetation/TBA_gam_utm36S.tif")
elevation_aoi1<-terra::rast("./_MyData/aoi1/Elevation/elevation-aoi1.tif")
ext(woodybiom_aoi1)

# inspect the data 
class(protected_areas)
class(woodybiom_aoi1)
# plot the woody biomass map for aoi1
woody_map<-ggplot() +
  tidyterra::geom_spatraster(data=woodybiom_aoi1) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(0.77,6.55),
                       oob=squish,
                       name="TBA m2/ha") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=1, col="black") +
  tidyterra::geom_spatvector(data=studyarea1_utm,
                             fill=NA,linewidth=1,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=0.5) +
  labs(title="Woody biomass 2016") +
  coord_sf(xlimits1,ylimits1,datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
woody_map  

# make elevation map  
elevation_map <- ggplot() +
  tidyterra::geom_spatraster(data=elevation_aoi1) +
  scale_fill_gradientn(colours=terrain.colors(10),
                       limits=c(500,2100),
                       oob=squish,
                       name="meters") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=1, col="black") +
  tidyterra::geom_spatvector(data=studyarea1_utm,
                             fill=NA,linewidth=1,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=0.5) +
  labs(title="Elevation") +
  coord_sf(xlimits1,ylimits1,datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
elevation_map  

# combine the maps with patchwork
all_maps<-woody_map +elevation_map +
  patchwork::plot_layout(ncol=2)
all_maps
ggsave("./figures/all_maps_wholeEcosystem.png", width = 18, height = 18, units = "cm",dpi=300)


############################
### explore your study area

# create 250 random points in your study area
set.seed(123)
rpoints <- terra::spatSample(studyarea2, size = 250, 
                             method = "random")
rpoints_utm <- terra::project(rpoints, terra::crs(studyarea2_utm))
plot(rpoints_utm, col = "red", pch = 20, cex = 1.5)

# plot the points
rpoints_map_aoi2<-ggplot() +
  tidyterra::geom_spatvector(data=rpoints_utm, size=0.5) +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=0.5) +
  labs(title="250 random points") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
rpoints_map_aoi2

# plot the woody biomass for the study area
woody_aoi2<-terra::crop(woodybiom_aoi1,saExt2) # crop to study area
class(woody_aoi2)
hist(woody_aoi2)
woody_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=woody_aoi2) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(0,15),
                       oob=squish,
                       name="TBA/ha") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Woody biomass 2016") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
woody_map_aoi2

# plot elevation map for the study area
elevation_aoi2<-terra::crop(elevation_aoi1,saExt2) # crop to study area 2
hist(elevation_aoi2)
elevation_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=elevation_aoi2) +
  scale_fill_gradientn(colours=RColorBrewer::brewer.pal(10,"BrBG"),
                       limits=c(1200,1900),
                       oob=squish,
                       name="meters") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=0.5) +
  labs(title="Elevation") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
elevation_map_aoi2

### continue for the layers that you have generated yourself 
### and downloaded from Earth Engine and you have put in your folder ./MyData
# rainfall map for the study area
rainfall_aoi1<-terra::rast("./_MyData/aoi1/rainfall/Mean_ChirpsAnnualRainfall2001_2016_aoi1.tif")
rainfall_aoi2<-terra::crop(rainfall_aoi1,saExt2) # crop to study area
class(rainfall_aoi2)
hist(rainfall_aoi2)

rainfall_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=rainfall_aoi2) +
  scale_fill_gradientn(colours=rev(viridis::mako(10)),
                       limits=c(600,1600),
                       oob=squish,
                       name="Yearly precipitation sum mean 2001-2016 ") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Rainfall") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
rainfall_map_aoi2

# plot distance to river dtr for the study area
dtr_aoi2<-terra::rast("./_MyData/aoi2/distancetoriver/distancetoriver-aoi2.tif")
dtr_aoi2<-terra::crop(dtr_aoi2,saExt2) # crop to study area
class(dtr_aoi2)
hist(dtr_aoi2)

dtr_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=dtr_aoi2) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(0,15000),
                       oob=squish,
                       name="Distance to River (meter)") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Distance to River") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
dtr_map_aoi2


# EVI 
EVI_aoi1<-terra::rast("./_MyData/aoi1/EVI/Mean_EVI_2001-2016 aoi1.tif")
EVI_aoi2<-terra::crop(EVI_aoi1,saExt2) # crop to study area
class(EVI_aoi2)
hist(EVI_aoi2)

EVI_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=EVI_aoi2) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(2000,4000),
                       oob=squish,
                       name="Mean EVI 2001-2016") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Enhanced Vegetation Index (EVI)") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
EVI_map_aoi2

# land 
landforms_aoi2<-terra::rast("./_MyData/aoi2/landforms/landforms-aoi2.tif")
landforms_aoi2<-terra::crop(landforms_aoi2,saExt2) # crop to study area
class(landforms_aoi2)
hist(landforms_aoi2) 

lf_classes <- data.frame(
  value = c(11, 12, 13, 14, 15, 21, 22, 23, 24, 31, 32, 33, 34, 41, 42),
  class = c("Peak/ridge (warm)", "Peak/ridge", "Peak/ridge (cool)", "Mountain/divide", "Cliff",
            "Upper slope (warm", "Upper slope", "Upper slope (cool)",
            "Upper slope (flat)", "Lower slope (warm)", "Lower slope", "Lower slope (cool)", "Lower slope (flat)", "Valley", "Valley (narrow)"),
  color = c("#141414", "#383838", "#808080", "#ebeb8f", "#f7d311", "#aa0000",
            "#d89382", "#ddc9c9", "#dccdce", "#1c6330", "#68aa63", "#b5c98e","#e1f0e5","#a975ba","#6f198c")
)

present_lf    <- terra::unique(landforms_aoi2)[, 1]
lf_present <- lf_classes[lf_classes$value %in% present_lf, ]
landforms_aoi2_fact <- landforms_aoi2
levels(landforms_aoi2_fact) <- lf_present[, c("value", "class")]
lf_colors <- setNames(lf_present$color, lf_present$class)

landforms_map_aoi2 <- ggplot() +
  tidyterra::geom_spatraster(data = landforms_aoi2_fact) +
  scale_fill_manual(values = lf_colors, name = "Cover",
                    na.value = "transparent", drop = TRUE) +
  tidyterra::geom_spatvector(data = protected_areas, fill = NA, linewidth = 0.5) +
  tidyterra::geom_spatvector(data = studyarea2_utm, fill = NA, linewidth = 0.5, col = "red") +
  tidyterra::geom_spatvector(data = lakes, fill = "lightblue", linewidth = 0.5) +
  tidyterra::geom_spatvector(data = rivers, col = "blue", linewidth = 1) +
  labs(title = "Landforms") +
  coord_sf(xlimits2, ylimits2, expand = FALSE, datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.2)

landforms_map_aoi2

# burning frequency map from 2001 - 2016
firefreq_aoi2<-terra::rast("./_MyData/aoi2/firefreq/FireFreq_2001-2016_aoi2.tif")
firefreq_aoi2<-terra::crop(firefreq_aoi2,saExt2) # crop to study area
class(firefreq_aoi2)
hist(firefreq_aoi2)

firefreq_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=firefreq_aoi2) +
  scale_fill_gradientn(colours= colorRampPalette(c("yellow", "#c81515"))(10),
                       limits=c(0,16),
                       oob=squish,
                       name="Fire Frequency 2001-2016") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Fire Frequency") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
firefreq_map_aoi2

# soil cation exchange capacity (CEC)
soilfertility_aoi2<-terra::rast("./_MyData/aoi2/soilfertility/CECsoilfertility-aoi2.tif")
soilfertility_aoi2<-terra::crop(soilfertility_aoi2,saExt2) # crop to study area
class(soilfertility_aoi2)
hist(soilfertility_aoi2)
soilfertility_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=soilfertility_aoi2) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(0,328),
                       oob=squish,
                       name="cation exchange capacity (mmol/kg)") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Soil Fertility") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
soilfertility_map_aoi2

# ESA worldcover map for the study area 
worldcover_aoi2<-terra::rast("./_MyData/aoi2/worldcover/esa_worldcover_2021_aoi2.tif")
worldcover_aoi2<-terra::crop(worldcover_aoi2,saExt2) # crop to study area
class(worldcover_aoi2)
hist(worldcover_aoi2)

wc_classes <- data.frame(
  value = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100),
  class = c("Tree cover", "Shrubland", "Grassland", "Cropland", "Built-up",
            "Bare / sparse vegetation", "Snow and ice", "Permanent water bodies",
            "Herbaceous wetland", "Mangroves", "Moss and lichen"),
  color = c("#006400", "#ffbb22", "#ffff4c", "#f096ff", "#fa0000", "#d2f1ca",
            "#f0f0f0", "#0064c8", "#0096a0", "#00cf75", "#fae6a0")
)

present    <- terra::unique(worldcover_aoi2)[, 1]
wc_present <- wc_classes[wc_classes$value %in% present, ]
worldcover_aoi2_fact <- worldcover_aoi2
levels(worldcover_aoi2_fact) <- wc_present[, c("value", "class")]
wc_colors <- setNames(wc_present$color, wc_present$class)

# 4. map
worldcover_map_aoi2 <- ggplot() +
  tidyterra::geom_spatraster(data = worldcover_aoi2_fact) +
  scale_fill_manual(values = wc_colors, name = "Cover",
                    na.value = "transparent", drop = TRUE) +
  tidyterra::geom_spatvector(data = protected_areas, fill = NA, linewidth = 0.5) +
  tidyterra::geom_spatvector(data = studyarea2_utm, fill = NA, linewidth = 0.5, col = "red") +
  tidyterra::geom_spatvector(data = lakes, fill = "lightblue", linewidth = 0.5) +
  tidyterra::geom_spatvector(data = rivers, col = "blue", linewidth = 1) +
  labs(title = "European Space Agency Worldcover") +
  coord_sf(xlimits2, ylimits2, expand = FALSE, datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.2)

worldcover_map_aoi2

#tree cover map 
treecover_aoi2<-terra::rast("./_MyData/aoi2/treecover/treecover-aoi2.tif")
treecover_aoi2<-terra::crop(treecover_aoi2,saExt2) # crop to study area
class(treecover_aoi2)
hist(treecover_aoi2)

treecover_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=treecover_aoi2) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(0,50),
                       oob=squish,
                       name="Tree cover %") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Tree cover") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
treecover_map_aoi2


# core protected areas part 
core_aoi1 <- terra::rast("./_MyData/aoi1/coreprotectedareas/core_protected_areas_aoi1.tif")
core_utm  <- terra::project(core_aoi1, "EPSG:32736", method = "near")  # keeps codes intact
core_protected_areas_aoi2 <- terra::crop(core_utm, saExt2)
core_protected_areas_aoi1 <-terra::crop(core_utm, saExt1) # crop to study area

core_protected_areas_map_aoi1 <-ggplot() +
    tidyterra::geom_spatraster(data = terra::as.factor(core_protected_areas_aoi1)) +
  scale_fill_manual(
    values = c("0" = "grey95",
               "1" = "#08306b",   # Ia
               "2" = "#4292c6",   # Ib
               "3" = "#006d2c",   # II
               "4" = "#74c476",   # III
               "5" = "#ffcc00"),  # IV
    labels = c("0" = "Not protected", "1" = "IUCN Ia", "2" = "IUCN Ib",
               "3" = "IUCN II", "4" = "IUCN III", "5" = "IUCN IV"),
    na.value = "transparent",
    name = "Category") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  labs(title="Core protected areas") +
  coord_sf(xlimits1,ylimits1,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
core_protected_areas_map_aoi1

core_protected_areas_map_aoi2 <-ggplot() +
    tidyterra::geom_spatraster(data = terra::as.factor(core_protected_areas_aoi1)) +
  scale_fill_manual(
    values = c("0" = "grey95",
               "1" = "#3379e1",   # Ia
               "2" = "#6bbef6",   # Ib
               "3" = "#2bc268",   # II
               "4" = "#acecae",   # III
               "5" = "#ffe680"),  # IV
    labels = c("0" = "Not protected", "1" = "IUCN Ia", "2" = "IUCN Ib",
               "3" = "IUCN II", "4" = "IUCN III", "5" = "IUCN IV"),
    na.value = "transparent",
    name = "Category") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Core protected areas") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
core_protected_areas_map_aoi2

# hills 
hills_aoi2<-terra::rast("./_MyData/aoi2/hills/hills-aoi2.tif")
hills_aoi2_numeric <- terra::classify(
  hills_aoi2,
  matrix(c(0, 0, 0, 1, 1, 1), ncol = 3, byrow = TRUE)
)
hills_aoi2_cat <- terra::as.factor(hills_aoi2_numeric)
levels(hills_aoi2_cat) <- c("No Hill", "Hill")

# Plot
hills_map_aoi2 <- ggplot() +
  tidyterra::geom_spatraster(data = hills_aoi2_cat) +
  scale_fill_manual(
    values = c( "No Hill" = "light grey" , "Hill" = "brown"),
    name = "Hills"
  ) +
  tidyterra::geom_spatvector(data = protected_areas, fill = NA, linewidth = 0.5) +
  tidyterra::geom_spatvector(data = studyarea2_utm, fill = NA, linewidth = 0.5, col = "red") +
  tidyterra::geom_spatvector(data = lakes, fill = "lightblue", linewidth = 0.5) +
  tidyterra::geom_spatvector(data = rivers, col = "blue", linewidth = 1) +
  labs(title = "Hills ") +
  coord_sf(xlimits2, ylimits2, expand = FALSE, datum = sf::st_crs(32736)) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.2)

hills_map_aoi2

# valleys 
valleys_aoi2<-terra::rast("./_MyData/aoi2/valleys/valleys-aoi2.tif")
class(valleys_aoi2)
hist(valleys_aoi2)

valleys_aoi2_numeric <- terra::classify(
  valleys_aoi2,
  matrix(c(0, 0, 0, 1, 1, 1), ncol = 3, byrow = TRUE)
)
valleys_aoi2_cat <- terra::as.factor(valleys_aoi2_numeric)
levels(valleys_aoi2_cat) <- c("No Valley", "Valley")

# Plot
valleys_map_aoi2 <- ggplot() +
  tidyterra::geom_spatraster(data = valleys_aoi2_cat) +
  scale_fill_manual(
    values = c( "No Valley" = "light grey" , "Valley" = "dark green"),
    name = "Valleys"
  ) +
  tidyterra::geom_spatvector(data = protected_areas, fill = NA, linewidth = 0.5) +
  tidyterra::geom_spatvector(data = studyarea2_utm, fill = NA, linewidth = 0.5, col = "red") +
  tidyterra::geom_spatvector(data = lakes, fill = "lightblue", linewidth = 0.5) +
  tidyterra::geom_spatvector(data = rivers, col = "blue", linewidth = 1) +
  labs(title = "Valleys ") +
  coord_sf(xlimits2, ylimits2, expand = FALSE, datum = sf::st_crs(32736)) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.2)

valleys_map_aoi2

# grazers 
grazers_sum_aoi2<-terra::rast("./_MyData/aoi2/grazers/grazers_sum_2022_aoi2.tif")
class(grazers_sum_aoi2)
hist(grazers_sum_aoi2)

grazers_sum_map_aoi2<-ggplot() +
  tidyterra::geom_spatraster(data=grazers_sum_aoi2) +
  scale_fill_gradientn(colours=rev(terrain.colors(6)),
                       limits=c(0,150),
                       oob=squish,
                       name="Livestock headcount") +
  tidyterra::geom_spatvector(data=protected_areas,
                             fill=NA,linewidth=0.5) +
  tidyterra::geom_spatvector(data=studyarea2_utm,
                             fill=NA,linewidth=0.5,col="red") +
  tidyterra::geom_spatvector(data=lakes,
                             fill="lightblue",linewidth=0.5) +
  tidyterra::geom_spatvector(data=rivers,
                             col="blue",linewidth=1) +
  labs(title="Livestock 2022") +
  coord_sf(xlimits2,ylimits2,expand=F,
           datum = sf::st_crs(32736)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank()) +
  ggspatial::annotation_scale(location="bl",width_hint=0.2)
grazers_sum_map_aoi2


# combine the maps with patchwork / expand the figure with more maps for which you download the data
all_maps_aoi2 <- woody_map_aoi2 + treecover_map_aoi2 + EVI_map_aoi2 + elevation_map_aoi2 + rainfall_map_aoi2 + soilfertility_map_aoi2 + worldcover_map_aoi2 + core_protected_areas_map_aoi2 +  firefreq_map_aoi2 + landforms_map_aoi2 +  grazers_sum_map_aoi2+ dtr_map_aoi2 + rpoints_map_aoi2 + patchwork::plot_layout(ncol=3)
all_maps_aoi2
ggsave("./figures/all_maps_wholeEcosystem.png", width = 40, height = 30, units = "cm",dpi=300)

#########################
# extract  the values of all raster layers in all_maps_aoi2 to the random points
elevation_points <- terra::extract(elevation_aoi2, rpoints_utm)
rainfall_points <- terra::extract(rainfall_aoi2, rpoints_utm)
hills_points <- terra::extract(hills_aoi2, rpoints_utm)
valleys_points <- terra::extract(valleys_aoi2, rpoints_utm)
valleys_points <- terra::extract(valleys_aoi2, rpoints_utm)
dist2river_points <- terra::extract(dtr_aoi2, rpoints_utm)
coreprotectedareas_points <- terra::extract(core_protected_areas_aoi2, rpoints_utm)
cec_points <- terra::extract(soilfertility_aoi2, rpoints_utm)
firefreq_points <- terra::extract(firefreq_aoi2, rpoints_utm)
woody_points <- terra::extract(woody_aoi2, rpoints_utm)
grazer_points <- terra::extract(grazers_sum_aoi2, rpoints_utm)
EVI_points <- terra::extract(EVI_aoi2, rpoints_utm)

# merge the different variable into a single table
# use woody biomass as the last variable
# remove the [,2] part from the variable names and save as a tibble
pointdata <- cbind(elevation_points[,2], EVI_points[,2], rainfall_points[,2], hills_points[,2], valleys_points[,2],
                   dist2river_points[,2], coreprotectedareas_points[,2], cec_points[,2],
                   firefreq_points[,2], grazer_points[,2], woody_points[,2]) |> 
              as_tibble(pointdata)
names(pointdata) <- c("elevation", "EVI", "rainfall", "hills", "valleys",
                    "distance2river", "core_protected_areas", "cec",
                    "FireFreq", "grazers","woody_tba" )
pointdata <- pointdata[complete.cases(pointdata),]
write_csv(pointdata,"./_MyData/pointdata.csv")


#########################
# plot how woody cover is predicted by different variables
# Create a correlation panel plot
library(psych)
psych::pairs.panels(
  pointdata ,
  method = "pearson",     # Correlation method (use "spearman" for rank correlation)
  hist.col = "lightblue",  # Color for histograms
  density = TRUE,          # Add density plots
  ellipses = F,         # Add correlation ellipses
  lm = TRUE,                # Add linear regression lines
  stars=T
)

# make long format
names(pointdata)
pointdata_long<-pivot_longer(data=pointdata,
                             cols = elevation:FireFreq, # all except woody
                             names_to ="pred_var",
                             values_to = "pred_val")
pointdata_long

# panel plot
ggplot(data=pointdata_long, mapping=aes(x=pred_val,y=woody_tba,group=pred_var)) +
  geom_point() +
  geom_smooth() +
  ylim(0,40) +
  facet_wrap(~pred_var,scales="free") 

ggsave("./figures/woody_tba_vs_predictors.png", width = 297, height = 210, units = "mm",dpi=300)

# do a pca
# Load the vegan package
library(vegan)
# Perform PCA using the rda() function, but remove the response variable woody_tba from the analysis
# this explores the linear correlation structure of the predictor variables
pca_result <- vegan::rda(pointdata |> dplyr::select(-woody_tba),
                         scale = TRUE)
# Display a summary of the PCA
summary(pca_result)

# Plot the PCA
plot(pca_result, scaling = 2, type="n", xlab="",ylab="")  # Use scaling = 1 for distance preservation, scaling = 2 for correlations
# Add points for samples
points(pca_result, display = "sites", pch=pointdata$core_protected_areas+1, col = pointdata$hills+1, bg = "blue", cex = 1)
# Add arrows for variables
arrows(0, 0, scores(pca_result, display = "species")[, 1], scores(pca_result, display = "species")[, 2], 
       length = 0.1, col = "red")
# Label the variables with arrows
text(scores(pca_result, display = "species")[, 1], scores(pca_result, display = "species")[, 2], 
     labels = colnames(pointdata), col = "red", cex = 0.8, pos = 4)
# Add axis labels and a title
title(main = "PCA Biplot")
xlabel <- paste("PC1 (", round(pca_result$CA$eig[1] / sum(pca_result$CA$eig) * 100, 1), "%)", sep = "")
ylabel <- paste("PC2 (", round(pca_result$CA$eig[2] / sum(pca_result$CA$eig) * 100, 1), "%)", sep = "")
title(xlab=xlabel)
title(ylab=ylabel)
# add contours for woody cover
vegan::ordisurf(pca_result, pointdata$woody_tba, add = TRUE, col = "green4") 