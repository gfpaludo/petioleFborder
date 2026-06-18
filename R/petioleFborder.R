# 2025, February 7th
# R package 'petioleFborder' package Version 1.0

# Creating and attaching the vector class which discriminates the points in four classes: apex, basis, right and left.
classify<-function(xy){
xy<-cbind(xy[,1:2],1:nrow(xy))          # Add an index
xy2<-cbind(xy, rep(3,length(xy[,1])))   # Add a fourth columns of threes
previa<-matrix(xy2[xy2[,2]==0,],ncol=4) # Select lines where y_b == 0
if(nrow(previa)==1){xy2[xy2[,2]==0,][4]<-0 } else{xy2[xy2[,2]==0,][,4]<-0}
md<-previa                              # Defining matrix
dir<-md[1,3]-1                          # Number to define right
esq<-md[nrow(md),3]+1                   # Number to define left
xy2[1:dir,4]<-1
xy2[esq:nrow(xy),4]<-2
xy<-xy2
return(xy)
}


#Function that makes the series of points to begin in the upper point of the leaf
startsMax<-function(xy){ 
  pre<-xy
  pre<-cbind(xy, 1:nrow(xy))
  pre<-pre[pre[,2]==max(pre[,2]),]
  if(is.vector(pre)==TRUE) {pre<-pre} else {pre<-pre[1,]}
  xy<-rbind(xy[pre[3]:nrow(xy),],xy[1:(pre[3]-1),])
}

# Usage:
# xy<-startsMax(xy)


#Function to bring the smallest value to 0 of x and 0 of y
relocate<-function(xy){
  pre<-matrix(0,nrow(xy),2)
  pre<-cbind(xy[,1]-min(xy[,1]),xy[,2]-min(xy[,2]))
  xy<-pre
}

# Example:
# xy<-relocate(xy)


#Function that converts polar to Cartesian coordinates
pol2car <- function(r, theta) {
  x <- r * cos(theta)
  y <- r * sin(theta)
  return(list(x = x, y = y))
}


# Function to convert polar to Cartesian (matrix to matrix)
pol2car_matrix <- function(r, theta) {
  x <- r * cos(theta)
  y <- r * sin(theta)
  xy_matriz<-as.matrix(cbind(x,y))
  return(xy_matriz)
}


# Function to convert from Cartesian to polar
car2pol <- function(x, y) {
  r <- sqrt(x^2 + y^2)
  theta <- atan2(y, x)
  return(list(r = r, theta = theta))
}


#Function to convert from Cartesian to polar (matrix to matrix)
car2pol_matrix <- function(x, y) {
  r <- sqrt(x^2 + y^2)
  theta <- atan2(y, x)
  r_theta_matrix<-as.matrix(cbind(r,theta))
  return(r_theta_matrix)
}


# Function that rotates a leaf to any angle
leafRotate <- function(xy,z) {
  grau<-z*pi/180
  x<-xy[,1]
  y<-xy[,2]
  xy_polares<-car2pol(x,y)
  novo_angulo_reg<-xy_polares$theta-grau
  xy<-pol2car(xy_polares$r,novo_angulo_reg)
  xy_novo<-pol2car_matrix(xy_polares$r, novo_angulo_reg)
  return(xy_novo)
}

# Example
# leafRotate(xy,10)


#Function for calculating the area of pixels per unit of y and x
#y
library(sf)
pixel_acum_y <- function(matrix_xy){
  m_xy<-matrix_xy
  pre_area_y<-0
  poligono <- st_polygon(list(rbind(m_xy[,1:2],m_xy[1,1:2])))
  for(i in 1:max(m_xy[,2])){
    retangulo = st_polygon(list(matrix(rbind(c(0, i-1), c(round(max(m_xy[,1])+10,0), i-1), c(round(max(m_xy[,1])+10,0), i), c(0, i), c(0, i-1)),ncol=2, byrow=FALSE)))
    poligono <- st_make_valid(poligono)   # A solution to self-intersection
    inter <- st_intersection(poligono, retangulo) 
    pre_area_y[i]<-st_area(inter, m^2)    # Area
  }
  area_y<-cbind(pre_area_y,1:length(pre_area_y))
  return(area_y=area_y)
}

# Example
# area_y<-pixel_acum_y(matrix_xy = xy) 
# plot(area_y[,1],type='l', main='s')


# x
pixel_acum_x<-function(matrix_xy){
  m_xy<-matrix_xy
  poligono <- st_polygon(list(rbind(m_xy[,1:2],m_xy[1,1:2])))
  pre_area_x<-0
  for(i in 1:max(m_xy[,1])){
    retangulo = st_polygon(list(matrix(rbind(c(i-1, 0), c(i-1,round(max(m_xy[,2])+10,0)), c(i, round(max(m_xy[,2])+10,0)), c(i, 0), c(i-1, 0)), ncol=2, byrow=FALSE)))
    poligono <- st_make_valid(poligono) # A solution to self-intersection
    inter <- st_intersection(poligono, retangulo)
    pre_area_x[i]<-st_area(inter, m^2) 
  }
  area_x<-cbind(pre_area_x, 1:length(pre_area_x))
  return(area_x=area_x)
}

# Example
# area_x<-pixel_acum_x(matrix_xy = xy) 
# plot(area_x[,1],type='l')


# Function to align the leaf via a linear regression of x ~ y
alignLeaf <- function(xy) {
 x<-xy[,1]
 y<-xy[,2]
 mod_yx<-lm(x~y)
 ca<-1
 co<-coefficients(mod_yx)[[2]]
 hip<-sqrt(ca^2+co^2)
  theta<- if(co>0){-acos(ca/hip)}else{acos(ca/hip)}
 xy_polares<-car2pol(x,y)
 novo_angulo_reg<-xy_polares$theta-theta
 xy<-pol2car(xy_polares$r,novo_angulo_reg)
 xy_novo<-pol2car_matrix(xy_polares$r, novo_angulo_reg)
 return( xy_novo)
}


#Função para alinhar a folha pelo ponto mais alto:
alignMaximum <- function(xy) {
 x<-xy[,1]
 y<-xy[,2]
 x_des<-x-mean(x) #x_deslocado
 y_des<-y-mean(y)
 hip<-sqrt(x_des^2+y_des^2)
 angulo<-atan2(y_des,x_des)
 hip_ang<-as.data.frame(cbind(hip, angulo))
 hip_ang_p<-hip_ang[hip_ang$angulo>=0,]
 dif<-hip_ang_p$angulo[hip_ang_p$hip==max(hip_ang_p$hip)]
  novo_angulo<-angulo-(dif-pi/2)
  xy_novo1<-pol2car(hip, novo_angulo)
  return(xy_novo1)
}


# Polygon area
area_pol<-function(matrix_xy = variavel){
  xm<-rbind(matrix_xy, matrix_xy[1,])
  area<-abs(sum(0.5*(xm[-nrow(xm),1]*xm[-c(1),2]- xm[-nrow(xm),2]*xm[-c(1),1])))
  return(area)
}

# Example
# polygon_example<-cbind(c(0,2,2,0),c(0,0,2,2)) 
# area_pol(polygon_example) #Must be 2



# Petiole algorithms ####
## f1, f2, f3 and f4 ####
petioleFborder_reg<-function(matrix_xy, method=1, max_proportion=0.2400111){
  xy<-matrix_xy  
  xy<-classify(xy)
  rho_estimates <- c(0.24, 0.32, 0.48, 0.48)
  if(method==1){
    if(max_proportion==0.2400111){max_proportion<-rho_estimates[method]}
    area_y<-pixel_acum_y(matrix_xy = xy)   
    corte_inicial<-8  
    
    y_max<-max(area_y[,1])
    x_no_ymax<-area_y[area_y[,1]==y_max][2]
    area_y_red<-area_y[1:x_no_ymax,]
    topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])
    
    d_reduzido<-area_y[(1+corte_inicial):topo,1] 
    x_reduzido<-area_y[(1+corte_inicial):topo,2]
    fim<-round(length(d_reduzido))
    
    res<-matrix(0,fim-3,1)
    for(i in 1:(fim-3)){
      res[i]<-sum((residuals(lm(d_reduzido[1:(i+2)]~x_reduzido[1:(i+2)]))^2))+
        sum((residuals(lm(d_reduzido[(i+3):fim]~x_reduzido[(i+3):fim]))^2))
    } 
    d_lm1_poligono<-cbind(res, (1:length(res)+12)) 
    eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==min(d_lm1_poligono[,1]))
    
    pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} 
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} 
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    return(pontos=c(pec_dir,pec_esq))
  } 
  if(method==2)
  {
    if(max_proportion==0.2400111){max_proportion<-rho_estimates[method]}
    area_y<-pixel_acum_y(matrix_xy = xy)  
    corte_inicial<-8 
    y_max<-max(area_y[,1])
    x_no_ymax<-area_y[area_y[,1]==y_max][2]
    area_y_red<-area_y[1:x_no_ymax,]
    topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])
    
    d_reduzido<-area_y[(1+corte_inicial):topo,1] #
    x_reduzido<-area_y[(1+corte_inicial):topo,2]
    fim<-round(length(d_reduzido))
    
    res<-matrix(0,fim-3,1)
    for(i in 1:(fim-3)){
      res[i]<-sum((residuals(lm(d_reduzido[1:(i+2)]~x_reduzido[1:(i+2)]))^2))+
        sum((residuals(lm(d_reduzido[(i+3):fim]~x_reduzido[(i+3):fim]))^2))
    } 
    x_res<-1:round(length(res)*0.6)
    reg_qua<-lm(res[1:round(length(res)*0.6)]~x_res+I(x_res^2))
    vertice<- 3+corte_inicial-coefficients(reg_qua)[2]/(2*coefficients(reg_qua)[3])
    vertice_pre<- -coefficients(reg_qua)[2]/(2*coefficients(reg_qua)[3])
    vertice_corrigido<- corte_inicial - coefficients(reg_qua)[2]/(2*coefficients(reg_qua)[3])
    res_x_res<-cbind(res[1:round(length(res)*0.6)],x_res)
    vertice_2_pre<-  res_x_res[,2][res_x_res[,1]==min(res_x_res[,1])]
    vertice_2<- corte_inicial + 3 + res_x_res[,2][res_x_res[,1]==min(res_x_res[,1])]
    eita<-c(0,vertice_2)
    
    pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} 
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]}
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    return(pontos=c(pec_dir,pec_esq))
  }
  
  if(method==3)
  {
    if(max_proportion==0.2400111){max_proportion<-rho_estimates[method]}
    area_y<-pixel_acum_y(matrix_xy = xy)
    corte_inicial<-8  
    
    y_max<-max(area_y[,1])
    x_no_ymax<-area_y[area_y[,1]==y_max][2]
    area_y_red<-area_y[1:x_no_ymax,]
    topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])
    
    d_reduzido<-area_y[(1+corte_inicial):topo,1] #
    x_reduzido<-area_y[(1+corte_inicial):topo,2]
    fim<-round(length(d_reduzido))
    
    res<-matrix(0,fim-3,1)
    for(i in 1:(fim-3)){
      res[i]<-sum((residuals( lm(d_reduzido[1:(i+2)]~x_reduzido[1:(i+2)]  ))^2))+
        sum((residuals( lm(d_reduzido[(i+3):fim]~x_reduzido[(i+3):fim] +I(x_reduzido[(i+3):fim]^2)) )^2))
    } 
    
    d_lm1_poligono<-cbind(res, (1:length(res)+12))
    eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==min(d_lm1_poligono[,1]))
    
    pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} #Inserido 9/set/24
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} #Inserido 9/set/24
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    return(pontos=c(pec_dir,pec_esq))
    
  }
  
  if(method==4)
  {
    if(max_proportion==0.2400111){max_proportion<-rho_estimates[method]}
    area_y<-pixel_acum_y(matrix_xy = xy)   
    corte_inicial<-8
    y_max<-max(area_y[,1])
    x_no_ymax<-area_y[area_y[,1]==y_max][2]
    area_y_red<-area_y[1:x_no_ymax,]
    topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])
    
    d_reduzido<-area_y[(1+corte_inicial):topo,1] #
    x_reduzido<-area_y[(1+corte_inicial):topo,2]
    fim<-round(length(d_reduzido))
    
    res<-matrix(0,fim-3,1)
    for(i in 1:(fim-3)){
      res[i]<-sum((residuals( lm(d_reduzido[1:(i+2)]~x_reduzido[1:(i+2)]  ))^2))+
        sum((residuals( lm(d_reduzido[(i+3):fim]~x_reduzido[(i+3):fim] +I(x_reduzido[(i+3):fim]^2)) )^2))
    } 
    x_res<-1:round(length(res)*0.6)
    reg_qua<-lm(res[1:round(length(res)*0.6)]~x_res+I(x_res^2))
    vertice<- 3+corte_inicial-coefficients(reg_qua)[2]/(2*coefficients(reg_qua)[3])
    vertice_pre<- -coefficients(reg_qua)[2]/(2*coefficients(reg_qua)[3])
    vertice_corrigido<- corte_inicial - coefficients(reg_qua)[2]/(2*coefficients(reg_qua)[3])
    res_x_res<-cbind(res[1:round(length(res)*0.6)],x_res)
    vertice_2_pre<-  res_x_res[,2][res_x_res[,1]==min(res_x_res[,1])]
    vertice_2<- corte_inicial + 3 + res_x_res[,2][res_x_res[,1]==min(res_x_res[,1])]
    eita<-c(0,vertice_2)
    
    pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} 
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} 
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    return(pontos=c(pec_dir,pec_esq))
  }
}

## f5 ####
petioleFborder_alt<-function(matrix_xy, max_proportion=0.5){
  xy<-matrix_xy  
  xy<-classify(xy)
  area_y<-pixel_acum_y(matrix_xy = xy)   
  corte_inicial<-8  

  y_max<-max(area_y[,1])
  x_no_ymax<-area_y[area_y[,1]==y_max][2]
  area_y_red<-area_y[1:x_no_ymax,]
  topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])

  d_reduzido<-area_y[(1+corte_inicial):topo,1] #
  x_reduzido<-area_y[(1+corte_inicial):topo,2]
  fim<-round(length(d_reduzido))
  
  linearizando<-lm(d_reduzido~ x_reduzido)
  d_red_pred<-d_reduzido-predict(linearizando)
  linearizado_df<-cbind(1:length(d_red_pred)+corte_inicial, d_red_pred)
  eita<-subset(linearizado_df, linearizado_df[,2]==min(linearizado_df[,2]))
  
  pontos<-xy[,3][xy[,2]>=eita[1]-1.1 & xy[,2]<=eita[1]+0.1]
  pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
  pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
  
  pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} 
  pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} 
  pec_dir<-pre_pec_dir[3]
  pec_esq<-pre_pec_esq[3]
  return(pontos=c(pec_dir,pec_esq))
}


## f6, f7, f8 and f9 #### 

petioleFborder_EA<-function(matrix_xy, method=1){
  xy<-matrix_xy  
  xy<-classify(xy)
  if(method==1){  
  area_y<-pixel_acum_y(matrix_xy = xy)  
  
  d_y_max<-subset(area_y,area_y[,1]==max(area_y[,1]))[1,]
  d_y_min<-subset(area_y,area_y[,2]==min(area_y[,2]))[1,]
  lm1<-lm(c(d_y_max[1],d_y_min[1]) ~ c(d_y_max[2],d_y_min[2]))
  
  a<-lm1$coefficients[[1]]
  b<-lm1$coefficients[[2]]
  seq_d_y<-1:d_y_max[2]
  pre_d_lm1_poligono<-0
  for(j in seq_d_y){
    x0<-area_y[j,2]
    y0<-area_y[j,1]
    pre_d_lm1_poligono[j]<-(b*x0-1*y0+a)/sqrt(b^2+(-1)^2) 
  }
  d_lm1_poligono<-cbind(pre_d_lm1_poligono, 1:length(pre_d_lm1_poligono))
  eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==max(d_lm1_poligono[,1]))
  pontos<-xy[,3][xy[,2]>=eita[2]-1.2 & xy[,2]<=eita[2]+0.2] 
  pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
  pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
  
  pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} #Inserido 9/set/24
  pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} #Inserido 9/set/24
  
  pec_dir<-pre_pec_dir[3]
  pec_esq<-pre_pec_esq[3]
  
  return(pontos=c(pec_dir,pec_esq))
  }
  if(method==2){
    area_y<-pixel_acum_y(matrix_xy = xy)  
    d_y_max<-subset(area_y,area_y[,1]==max(area_y[,1]))[1,]
    d_y_min<-area_y[10,]
    lm1<-lm(c(d_y_max[1],d_y_min[1]) ~ c(d_y_max[2],d_y_min[2]))
    
    a<-lm1$coefficients[[1]]
    b<-lm1$coefficients[[2]]
    seq_d_y<-1:d_y_max[2]
    pre_d_lm1_poligono<-0
    for(j in seq_d_y){
      x0<-area_y[j,2]
      y0<-area_y[j,1]
      pre_d_lm1_poligono[j]<-(b*x0-1*y0+a)/sqrt(b^2+(-1)^2) 
    }
    d_lm1_poligono_a<-cbind(pre_d_lm1_poligono, 1:length(pre_d_lm1_poligono))
    d_lm1_poligono<-d_lm1_poligono_a[-c(1:9),]
    eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==max(d_lm1_poligono[,1]))
    pontos<-xy[,3][xy[,2]>=eita[2]-1.2 & xy[,2]<=eita[2]+0.2] 
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} #Inserido 9/set/24
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} #Inserido 9/set/24
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    
    return(pontos=c(pec_dir,pec_esq))
  }
  if(method==3){
    area_y<-pixel_acum_y(matrix_xy = xy) 
    area_x<-pixel_acum_x(matrix_xy = xy) 
    
    d_y_max<-subset(area_y,area_y[,1]==max(area_y[,1]))[1,]
    d_y_min<-subset(area_y,area_y[,2]==min(area_y[,2]))[1,]
    lm1<-lm(c(d_y_max[1],d_y_min[1]) ~ c(d_y_max[2],d_y_min[2]))
    
    a<-lm1$coefficients[[1]]
    b<-lm1$coefficients[[2]]
    seq_d_y<-1:d_y_max[2]
    pre_d_lm1_poligono<-0
    for(j in seq_d_y){
      x0<-area_y[j,2]
      y0<-area_y[j,1]
      pre_d_lm1_poligono[j]<-(b*x0-1*y0+a)/sqrt(b^2+(-1)^2) 
    }
    d_lm1_poligono<-cbind(pre_d_lm1_poligono, 1:length(pre_d_lm1_poligono))
    eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==max(d_lm1_poligono[,1]))
    pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {pt_dir[pt_dir[,1]==min(pt_dir[,1])] }
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {pt_esq[pt_esq[,1]==max(pt_esq[,1])]}
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    
    xy_peciolo_pre<-xy[xy[,2]<eita[2]-2,1:2]
    
    xy_peciolo<-xy_peciolo_pre[4:nrow(xy_peciolo_pre),] 
    min_pec_x<-min(xy_peciolo[nrow(xy_peciolo),1])
    max_pec_x<-max(xy_peciolo[1,1])
    
    proximal<-xy[xy[,2]<=d_y_max[2] & xy[,2]>=eita[2],1:2]
    area_x_proximal<-pixel_acum_x(matrix_xy = proximal) 
    
    area_x_p_range<-area_x_proximal[area_x_proximal[,2]>=min_pec_x & area_x_proximal[,2]<=max_pec_x,]
    Cmin<-max(area_x_proximal[,1])-min(area_x_p_range[,1])
    P_Elen<-eita[2]+Cmin
    
    pontos_C<-xy[,3][xy[,2]>=P_Elen-1.1 & xy[,2]<=P_Elen+0.1]
    pt_dir_C<-xy[pontos_C,][xy[pontos_C,4]==1,] 
    pt_esq_C<-xy[pontos_C,][xy[pontos_C,4]==2,] 
    
    pre_pec_dir_C<-if(is.vector(pt_dir_C)==TRUE) {pt_dir_C} else {pt_dir_C[pt_dir_C[,1]==min(pt_dir_C[,1])] }
    pre_pec_esq_C<-if(is.vector(pt_esq_C)==TRUE) {pt_esq_C} else {pt_esq_C[pt_esq_C[,1]==max(pt_esq_C[,1])]}
    
    #pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {(pt_dir[order(pt_dir[,1]),])[1,]} #Inserido 9/set/24
    #pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {(pt_esq[order(pt_esq[,1],decreasing=TRUE),])[1,]} #Inserido 9/set/24
    pec_dir_C<-pre_pec_dir_C[3]
    pec_esq_C<-pre_pec_esq_C[3]
    
    
    return(pontos=c(pec_dir_C,pec_esq_C))
  }
  if(method==4){
    area_y<-pixel_acum_y(matrix_xy = xy)  
    d_y_max<-subset(area_y,area_y[,1]==max(area_y[,1]))[1,]
    d_y_min<-subset(area_y,area_y[,2]==min(area_y[,2]))[1,]
    
    lm1<-lm(c(d_y_max[1],d_y_min[1]) ~ c(d_y_max[2],d_y_min[2]))
    
    a<-lm1$coefficients[[1]]
    b<-lm1$coefficients[[2]]
    seq_d_y<-1:d_y_max[2]
    pre_d_lm1_poligono<-0
    for(j in seq_d_y){
      x0<-area_y[j,2]
      y0<-area_y[j,1]
      pre_d_lm1_poligono[j]<-(b*x0-1*y0+a)/sqrt(b^2+(-1)^2) 
    }
    d_lm1_poligono<-cbind(pre_d_lm1_poligono, 1:length(pre_d_lm1_poligono))
    eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==max(d_lm1_poligono[,1]))
    pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
    pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
    pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
    
    pre_pec_dir<-if(is.vector(pt_dir)==TRUE) {pt_dir} else {pt_dir[pt_dir[,1]==min(pt_dir[,1])] }
    pre_pec_esq<-if(is.vector(pt_esq)==TRUE) {pt_esq} else {pt_esq[pt_esq[,1]==max(pt_esq[,1])]}
    pec_dir<-pre_pec_dir[3]
    pec_esq<-pre_pec_esq[3]
    
    xy_peciolo_pre<-xy[xy[,2]<eita[2]-2,1:2]
    xy_peciolo<-xy_peciolo_pre[4:nrow(xy_peciolo_pre),] 
    min_pec_x<-min(xy_peciolo[,1])
    max_pec_x<-max(xy_peciolo[,1])
    
    proximal<-xy[xy[,2]<=d_y_max[2] & xy[,2]>=eita[2],1:2]
    area_x_proximal<-pixel_acum_x(matrix_xy = proximal) 
    
    area_x_p_range<-area_x_proximal[area_x_proximal[,2]>=min_pec_x & area_x_proximal[,2]<=max_pec_x,]
    Cmin<-max(area_x_proximal[,1])-min(area_x_p_range[,1])
    P_Elen<-eita[2]+Cmin
    
    pontos_C<-xy[,3][xy[,2]>=P_Elen-1.1 & xy[,2]<=P_Elen+0.1]
    pt_dir_C<-xy[pontos_C,][xy[pontos_C,4]==1,] 
    pt_esq_C<-xy[pontos_C,][xy[pontos_C,4]==2,] 
    
    pre_pec_dir_C<-if(is.vector(pt_dir_C)==TRUE) {pt_dir_C} else {pt_dir_C[pt_dir_C[,1]==min(pt_dir_C[,1])] }
    pre_pec_esq_C<-if(is.vector(pt_esq_C)==TRUE) {pt_esq_C} else {pt_esq_C[pt_esq_C[,1]==max(pt_esq_C[,1])]}
    pec_dir_C<-pre_pec_dir_C[3]
    pec_esq_C<-pre_pec_esq_C[3]
    
    return(pontos=c(pec_dir_C,pec_esq_C))
    
    
    }
}







# f10 #### 
petioleFborder_per<-function(matrix_xy, max_proportion=0.15){
  xy<-matrix_xy  
  xy<-classify(xy)
  
  base  <- which(xy[,4]==0)
  b2d <- base-1
  b2e <- base+1
  pol_parcial<-xy[b2d:b2e,]
  max(pol_parcial[,2])
  xy[b2d,][2]
  xy[b2e,][2]

  sqrt((xy[b2e,][1]-xy[b2d,][1])^2+(xy[b2d,][2]-xy[b2e,][2])^2)
  
  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  perimetros_pre<-matrix(0,lim,7)
  for(i in 1:lim){
    b2d_n <- base-(1+i)-36
    b2e_n <- base+(1+i)
    perimetros_pre[i,1]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }
  
  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  for(i in 1:lim){
    b2d_n <- base-(1+i)-24
    b2e_n <- base+(1+i)
    perimetros_pre[i,2]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }

  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  for(i in 1:lim){
    b2d_n <- base-(1+i)-12
    b2e_n <- base+(1+i)
    perimetros_pre[i,3]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }

  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  for(i in 1:lim){
    b2d_n <- base-(1+i)
    b2e_n <- base+(1+i)
    perimetros_pre[i,4]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }

  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  for(i in 1:lim){
    b2d_n <- base-(1+i)
    b2e_n <- base+(1+i)+12
    perimetros_pre[i,5]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }

  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  for(i in 1:lim){
    b2d_n <- base-(1+i)
    b2e_n <- base+(1+i)+24
    perimetros_pre[i,6]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }

  lim<-min(c(b2d,nrow(xy)-b2e))/2-1 -15 
  for(i in 1:lim){
    b2d_n <- base-(1+i)
    b2e_n <- base+(1+i)+36
    perimetros_pre[i,7]<-sqrt((xy[b2e_n,][1]-xy[b2d_n,][1])^2+(xy[b2d_n,][2]-xy[b2e_n,][2])^2)
  }

  passo<-colMeans(perimetros_pre)
  reduzido<-max.col(-t(passo))
  reduzido
  perimetros<-perimetros_pre[,reduzido]

  perimetros<-perimetros_pre[,reduzido]
  reduzido
  
  correction_left  <- c(36,24,12,0, 0, 0, 0)
  correction_right <- c( 0, 0, 0,0,12,24,36)
  
  area_y<-as.data.frame(cbind(perimetros, 1:length(perimetros)))

  which(is.na(perimetros))
  
  sum(area_y[,1])
  
  max_proportion<-0.6
  corte_inicial<-10 

  y_max<-max(area_y[,1])
  x_no_ymax<-area_y[area_y[,1]==y_max,2][1]
  area_y_red<-area_y[1:x_no_ymax,]
  topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])

  d_reduzido<-area_y[(1+corte_inicial):topo,1] 
  x_reduzido<-area_y[(1+corte_inicial):topo,2]
  fim<-round(length(d_reduzido))

  y_max<-max(area_y[,1])
  x_no_ymax<-area_y[area_y[,1]==y_max,2][1]
  
  area_y_red<-area_y[1:x_no_ymax,]
  topo<-length(area_y_red[area_y_red[,1]<=(max_proportion*y_max),1])
  
  d_y_max<-area_y[topo,]
  d_y_min<-area_y[11,] 
  lm1<-lm(c(as.numeric(d_y_max[1]),as.numeric(d_y_min[1])) ~ c(as.numeric(d_y_max[2]),as.numeric(d_y_min[2])))
  
  is.numeric(d_y_max[2])

  perimetro_y_novo<-cbind(d_reduzido,x_reduzido)
  a<-lm1$coefficients[[1]]
  b<-lm1$coefficients[[2]]
  seq_d_y<-1:length(perimetro_y_novo[,1])

  pre_d_lm1_poligono<-vector(length = length(seq_d_y))
  for(j in seq_d_y){
    x0<-perimetro_y_novo[j,2]
    y0<-perimetro_y_novo[j,1]
    pre_d_lm1_poligono[j]<-(b*x0-1*y0+a)/sqrt(b^2+(-1)^2) 
  }
  d_lm1_poligono<-cbind(pre_d_lm1_poligono, 1:length(pre_d_lm1_poligono))
  eita<-subset(d_lm1_poligono,d_lm1_poligono[,1]==max(d_lm1_poligono[,1])) 

  pontos<-xy[,3][xy[,2]>=eita[2]-1.1 & xy[,2]<=eita[2]+0.1]
  pt_dir<-xy[pontos,][xy[pontos,4]==1,] 
  pt_esq<-xy[pontos,][xy[pontos,4]==2,] 
  
  elemento_base<-subset(xy, xy[,4]==0)[,3]
  elemento_mudanca<-eita[2]
  pec_dir_simples<-  c(-36,-24,-12, 0, 0, 0, 0)[reduzido] + elemento_base-elemento_mudanca-corte_inicial
  pec_esq_simples <- c( 0, 0, 0, 0,36,24,12)[reduzido] + elemento_base+elemento_mudanca+corte_inicial
  
  pec_dir_simples
  pec_esq_simples
  return(pontos=c(pec_dir_simples,pec_esq_simples))
}
