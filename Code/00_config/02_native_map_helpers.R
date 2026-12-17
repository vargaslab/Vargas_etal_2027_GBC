# Display native MODIS cells with their correct geographic coverage.
# All statistical calculations stay on the native grid. Only map rendering is
# reprojected, using nearest-neighbour sampling and the original NoData mask.
native_map_project <- function(dt, columns, reference_path, output_path, resolution = 0.05) {
  stopifnot(all(c('x','y',columns)%in%names(dt)),length(columns)>0)
  ref<-terra::rast(reference_path)[[1]]
  cell<-terra::cellFromXY(ref,as.matrix(dt[,c('x','y'),with=FALSE]))
  stopifnot(!anyNA(cell),!anyDuplicated(cell))
  xy<-terra::xyFromCell(ref,cell)
  stopifnot(max(abs(xy[,1]-dt$x))<1e-5,max(abs(xy[,2]-dt$y))<1e-5)
  target<-terra::rast(xmin=-180,xmax=180,ymin=-60,ymax=84,
                      resolution=resolution,crs='EPSG:4326')
  dir.create(dirname(output_path),recursive=TRUE,showWarnings=FALSE)
  pieces<-character(length(columns))
  for(j in seq_along(columns)) {
    v<-rep(NA_real_,terra::ncell(ref));v[cell]<-dt[[columns[j]]]
    src<-terra::setValues(terra::rast(ref),v);names(src)<-columns[j]
    pieces[j]<-paste0(output_path,'.layer',j,'.tif')
    terra::project(src,target,method='near',use_gdal=FALSE,threads=TRUE,filename=pieces[j],
                   overwrite=TRUE,datatype='FLT8S',gdal='COMPRESS=LZW')
    rm(v,src);invisible(gc(FALSE))
  }
  stack<-terra::rast(pieces);names(stack)<-columns
  terra::writeRaster(stack,output_path,overwrite=TRUE,datatype='FLT8S',gdal='COMPRESS=LZW')
  rm(stack);invisible(gc(FALSE));unlink(pieces)
  result<-terra::rast(output_path)
  data.table::fwrite(data.table::data.table(layer=columns,source_records=nrow(dt),
      source_resolution_m=terra::res(ref)[1],display_resolution_degrees=resolution,
      method='exact_inverse_nearest_neighbour_display_only',CRS='EPSG:4326',
      statistical_grid='unchanged_native_MODIS_sinusoidal'),paste0(output_path,'.csv'))
  result
}

native_map_raster_annotation <- function(r, colours) {
  # Raster grobs avoid millions of separate polygons and the resulting hairline
  # seams. Extents are pixel edges; matrix row one is the northernmost row.
  stopifnot(length(colours)==terra::ncell(r))
  image<-grDevices::as.raster(matrix(colours,nrow=terra::nrow(r),ncol=terra::ncol(r),byrow=TRUE))
  e<-as.vector(terra::ext(r))
  ggplot2::annotation_raster(image,xmin=e[1],xmax=e[2],ymin=e[3],ymax=e[4],interpolate=FALSE)
}

native_map_continuous_layer <- function(r, fill_scale) {
  v<-terra::values(r,mat=FALSE)
  cols<-fill_scale$map(fill_scale$transform(v));cols[!is.finite(v)]<-'#00000000'
  layer<-native_map_raster_annotation(r,cols)
  limits<-range(v[is.finite(v)])
  list(layer,ggplot2::geom_tile(data=data.frame(lon=0,lat=0,fill_value=limits),
       ggplot2::aes(lon,lat,fill=fill_value),width=0,height=0,inherit.aes=FALSE,show.legend=TRUE))
}

native_map_category_layer <- function(r, levels, palette) {
  v<-terra::values(r,mat=FALSE);ids<-as.integer(v)
  stopifnot(all(is.na(ids)|(ids>=1&ids<=length(levels))))
  cols<-rep('#00000000',length(v));valid<-is.finite(v)
  cols[valid]<-unname(palette[levels[ids[valid]]]);stopifnot(!anyNA(cols))
  list(native_map_raster_annotation(r,cols),
       ggplot2::geom_tile(data=data.frame(lon=0,lat=0,map_class=factor(levels,levels=levels)),
         ggplot2::aes(lon,lat,fill=map_class),width=0,height=0,inherit.aes=FALSE,show.legend=TRUE))
}
