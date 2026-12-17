library(plyr)
library(tidyverse)
library(openxlsx)
library(fossilbrush)
library(stringr)
library(RColorBrewer)
library(geoscale)
library(scales)
library(patchwork)
library(deeptime)
library(ggraph)
library(igraph)
library(furrr)
library(parallel)
library(ggpubr)
library(ggside)
library(slider)

lat_length <- 15
lat_zone <- seq(-90+lat_length/2,90-lat_length/2,lat_length)
lat_zone <- tibble(lat=lat_zone ,
                   lat1=lat_zone-lat_length/2,
                   lat2=lat_zone+lat_length/2)

# Data cleaning #strata cleaning part from Eichenseer et al., 2019
pbdb<- 
    pbdb %>% 
    dplyr::filter(accepted_rank %in% c("species","genus")) 
pbdb<- 
    pbdb %>% 
    mutate(genus=
               map_chr(genus,function(genus){
                   if (grepl(" (",genus,fixed = TRUE)){
                       strsplit(genus,' \\(')[[1]][1]
                   }else{genus}
                   
               })
    )

stages2 <- read.csv("data/stages_to_bin.csv")
for (i in 1:ncol(pbdb)) {
    pbdb[which(is.na(pbdb[,i]) & is.character(pbdb[,i])),i] <-""
}
length(unique(pbdb$genus))
stages <- as.character(stages2$stage)
sstages <- as.character(stages2$stage)
subepochs <- as.character(levels(factor(stages2$subepoch)))
subepochs <- subepochs[-length(subepochs)] 
epochs <- as.character(levels(factor(stages2$epoch)))
periods <- as.character(levels(factor(stages2$period)))

pbdb$early_interval <- as.character(pbdb$early_interval)
pbdb$late_interval <- as.character(pbdb$late_interval)

pbdb$late_interval[which(is.na(pbdb$late_interval))]<-""
pbdb$early_interval[which(is.na(pbdb$late_interval))]<-""
pbdb<-pbdb[-which(is.na(pbdb$genus)),]
allnames <- unique(c(pbdb$early_interval, pbdb$late_interval))

pbdb$late_interval[which(pbdb$late_interval == "")] <- pbdb$early_interval[which(pbdb$late_interval == "")]
pbdb$late_interval[which(is.na(pbdb$late_interval))] <- pbdb$early_interval[which(is.na(pbdb$late_interval))]

early_int <- rep("YYY",nrow(pbdb)) 
late_int <- rep("ZZZ",nrow(pbdb)) 

for (i in 1:nrow(stages2)) {
    early_int[which(pbdb$early_interval %in% allnames[
        which(sapply(allnames,function(x) grepl(as.character(stages2$stage[i]),x)))])] <- as.character(stages2$stage[i])
    
    early_int[which(pbdb$early_interval %in% subepochs & pbdb$early_interval %in% allnames[
        which(sapply(allnames,function(x) as.character(stages2$subepoch[i]) %in% x))])] <- as.character(stages2$stage[
            which(stages2$subepoch == stages2$subepoch[i])][which.max(stages2$age[which(stages2$subepoch == stages2$subepoch[i])])] ) 
    
    early_int[which(pbdb$early_interval %in% epochs & pbdb$early_interval %in% allnames[
        which(sapply(allnames,function(x) as.character(stages2$epoch[i]) %in% x))])] <- as.character(stages2$stage[
            which(stages2$epoch == stages2$epoch[i])][which.max(stages2$age[which(stages2$epoch == stages2$epoch[i])])])
    
    early_int[which(pbdb$early_interval %in% periods & pbdb$early_interval %in% allnames[
        which(sapply(allnames,function(x) as.character(stages2$epoch[i]) %in% x))])] <- as.character(stages2$stage[
            which(stages2$period == stages2$period[i])][which.max(stages2$age[which(stages2$period == stages2$period[i])])])
    
    late_int[which(pbdb$late_interval %in% allnames[
        which(sapply(allnames,function(x) grepl(as.character(stages2$stage[i]),x)))])] <- as.character(stages2$stage[i])
    
    late_int[which(pbdb$late_interval %in% subepochs & pbdb$late_interval %in% allnames[
        which(sapply(allnames,function(x) as.character(stages2$subepoch[i]) %in% x))])] <- as.character(stages2$stage[
            which(stages2$subepoch == stages2$subepoch[i])][which.min(stages2$age[which(stages2$subepoch == stages2$subepoch[i])])] ) 
    
    late_int[which(pbdb$late_interval %in% epochs & pbdb$late_interval %in% allnames[
        which(sapply(allnames,function(x) as.character(stages2$epoch[i]) %in% x))])] <- as.character(stages2$stage[
            which(stages2$subepoch == stages2$subepoch[i])][which.min(stages2$age[which(stages2$subepoch == stages2$subepoch[i])])] ) 
    
    late_int[which(pbdb$late_interval %in% periods & pbdb$late_interval %in% allnames[
        which(sapply(allnames,function(x) as.character(stages2$epoch[i]) %in% x))])] <- as.character(stages2$stage[
            which(stages2$period == stages2$period[i])][which.min(stages2$age[which(stages2$period == stages2$period[i])])])
}

mis_stages <- read.csv(file="data/stage_assignment_stratigraphic_names.csv", header=TRUE, sep=",") 

early_stage_id <- mis_stages$early_stage
late_stage_id <- mis_stages$late_stage

trim.leading <- function (x)  sub("^\\s+", "", x) 
early_stage_id  <- trim.leading(early_stage_id)
late_stage_id <- trim.leading(late_stage_id)

for (i in 1:nrow(mis_stages)) {
    early_int[which(pbdb$early_interval == mis_stages$ori_name[i])] <- as.character(early_stage_id[i])
    late_int[which(pbdb$late_interval == mis_stages$ori_name[i])] <- as.character(late_stage_id[i])
}

thestage <- rep("SSS",nrow(pbdb))

for(i in 1:length(sstages)){
    thestage[which(early_int == sstages[i] & late_int == sstages[i])] <- sstages[i]
    if(i == 49) thestage[which(early_int == sstages[i] & late_int == sstages[i+1])] <- sstages[i]
    if(i %in% c(96,97,98,99)) thestage[which(early_int == sstages[i] & late_int %in% sstages[c(96,97,98,99)])] <- sstages[i]
}


sstages2 <- c(sstages[11:48], "Induan",
              sstages[51:95],"Gelasian")
thestage[which(thestage %in% c("Induan", "Olenekian"))] <- "Induan"
thestage[which(thestage %in% c("Gelasian", "Calabrian", "Middle Pleistocene", "Late Pleistocene"))] <- "Gelasian"
stage <- thestage
pbdb <- cbind(pbdb,stage)
pbdb <- pbdb[which(pbdb$stage != "SSS"),]


genus_same_name_list <-  pbdb %>% 
    distinct(family,genus) %>% 
    count(genus) %>% 
    arrange(desc(n)) %>% 
    filter(n>1 & genus!="NO_GENUS_SPECIFIED") %>% 
    select(genus) %>% unlist() %>% unname()

pbdb<- pbdb %>% 
    mutate(genus=case_when(
        genus %in% genus_same_name_list ~ paste(genus,family,sep = "_"),
        T~ genus
    ))


pbdb <- pbdb %>% filter(genus != "NO_GENUS_SPECIFIED")



pbdb <- clean_dt_fossilbrush(
    pbdb
)$cleaned 

pbdb <- pbdb %>% 
    mutate(lat_zones_no = cut(paleolat, seq(-90, 90, lat_length), right = FALSE, include.lowest = T,labels=F)) %>% 
    left_join(lat_zone %>%rename(lat_zone_mid=lat) %>%  mutate(lat_zones_no=1:nrow(.)),by="lat_zones_no") %>% 
    select(-lat_zones_no)

#sampling condition
sample_condition <- 
    pbdb %>% 
    group_by(stage,lat_zone_mid) %>% 
    summarise(n_occ=length(unique(occurrence_no)),
              n_collection=length(unique(collection_no)),
              n_genus=length(unique(genus)),
              .groups = "drop"
    ) %>% 
    left_join(stage_used %>% mutate(stage_length=max_ma-min_ma) %>% select(stage,stage_length,mean_ma),
              by=c("stage"="stage")) %>% 
    pivot_longer(cols = n_occ:n_genus,values_to = "value",names_to = "type") %>%
    group_by(type) %>% 
    nest()

subsample_condition <- 
    pbdb %>% 
    group_by(stage,lat_zone_mid) %>% 
    summarise(n_occ=length(unique(occurrence_no)),
              n_collection=length(unique(collection_no)),
              n_genus=length(unique(genus)),
              .groups = "drop"
    ) %>% 
    left_join(stage_used %>% mutate(stage_length=max_ma-min_ma) %>% select(stage,stage_length,mean_ma),
              by=c("stage"="stage")) 

# indices for latitudinal shifts
genus_lat_info <- pbdb %>% 
    filter((is_extant_genus != "extant") | (is.na(is_extant_genus))) %>% 
    group_by(genus,family,order,class,phylum) %>% 
    count(lat_zone_mid,mean_age) %>% 
    nest() %>% 
    ungroup()


invasion_stage_lat_prob <- tibble(stage_now=stage_used$stage[1:(nrow(stage_used)-1)],
                                  stage_before=stage_used$stage[2:nrow(stage_used)]) %>% 
    left_join(stage_used %>% select(stage,mean_ma),
              by=c("stage_now"="stage")) %>% 
    
    mutate(rates=future_pmap(list(stage_now,stage_before),function(stage_now,stage_before){
        rate_invasion_cal(stage_now,stage_before,pbdb,lat_zone)
    }))

invasion_stage_lat_probs <- invasion_stage_lat_prob%>% 
    left_join(stage_used %>% mutate(stage_length=max_ma-min_ma) %>% select(stage,stage_length),
              by=c("stage_now"="stage")) %>% 
    unnest(rates) %>% 
    pivot_longer(cols = genus_lat_now_num:invasion_potential_lat_magnitude_abs,values_to = "value",names_to = "type") %>%
    group_by(type) %>% 
    nest() %>% 
    ungroup() 

invasion_stage_lat_prob_subsample <-
    tibble(index=1:5000) %>% 
    mutate(
        
        indices=  future_map(index,function(index){
            
            tibble(stage_now=stage_used$stage[1:(nrow(stage_used)-1)],
                   stage_before=stage_used$stage[2:nrow(stage_used)]) %>% 
                left_join(stage_used %>% select(stage,mean_ma),
                          by=c("stage_now"="stage")) %>% 
                
                mutate(rates=future_pmap(list(stage_now,stage_before),function(stage_now,stage_before){
                    rate_invasion_cal(stage_now,stage_before,
                                      
                                      pbdb %>% 
                                          filter(stage %in% c(stage_now,stage_before)) %>% 
                                          group_by(stage,lat_zone_mid) %>% 
                                          nest() %>% 
                                          ungroup() %>% 
                                          mutate(n_occ=map_dbl(data,nrow)) %>% 
                                          mutate(data=map(data,function(data){
                                              data %>% 
                                                  slice(sample(1:nrow(.),400,replace=T))
                                          })) %>% 
                                          select(-n_occ) %>% 
                                          unnest(data),
                                      
                                      lat_zone)
                }))
            
            
        })
        
    )

invasion_stage_lat_prob_subsample_mean <- 
    invasion_stage_lat_prob_subsample %>% 
    unnest(indices) %>% 
    unnest(rates) %>% 
    group_by(stage_now, stage_before, mean_ma, lat_receive) %>% 
    summarise(across(genus_lat_now_num:invasion_potential_lat_magnitude_abs,
                     list(
                         mean=mean
                     ),na.rm=T
                     
    ),
    .groups = "drop")



invasion_stage_lat_prob_subsample_mean <- invasion_stage_lat_prob_subsample_mean %>% 
    left_join(stage_used %>% mutate(stage_length=max_ma-min_ma) %>% select(stage,stage_length),
              by=c("stage_now"="stage")) %>% 
    pivot_longer(cols = genus_lat_now_num_mean:invasion_potential_lat_magnitude_abs_mean,values_to = "value",names_to = "type") %>%
    group_by(type) %>% 
    nest() %>% 
    ungroup() 




invasion_stage_lat_prob_subsample_ref <-
    tibble(index=1:5000) %>% 
    mutate(
        
        indices=  future_map(index,function(index){
            
            tibble(stage_now=stage_used$stage[1:(nrow(stage_used)-1)],
                   stage_before=stage_used$stage[2:nrow(stage_used)]) %>% 
                left_join(stage_used %>% select(stage,mean_ma),
                          by=c("stage_now"="stage")) %>% 
                
                mutate(rates=future_pmap(list(stage_now,stage_before),function(stage_now,stage_before){
                    rate_invasion_cal(stage_now,stage_before,
                                      
                                      pbdb %>% 
                                          
                  
                                          
                                          filter(stage %in% c(stage_now,stage_before)) %>% 
                                          group_by(stage,lat_zone_mid) %>% 
                                          nest() %>% 
                                          ungroup() %>% 
                               
                                          mutate(data=map(data,function(data2){
                                              
                                              data2 %>% 
                                                  group_by(reference_no) %>% 
                                                  nest() %>% 
                                                  ungroup() %>% 
                                                  slice(sample(1:nrow(.),min(c(100,nrow(.))),replace=F)) %>% 
                                        
                                                  unnest(data)
                                          })) %>% 
                           
                                          unnest(data),
                                      
                                      lat_zone)
                }))
            
            
        })
        
    )

invasion_stage_lat_prob_subsample_col <-
    tibble(index=1:5000) %>% 
    mutate(
        
        indices=  future_map(index,function(index){
            
            tibble(stage_now=stage_used$stage[1:(nrow(stage_used)-1)],
                   stage_before=stage_used$stage[2:nrow(stage_used)]) %>% 
                left_join(stage_used %>% select(stage,mean_ma),
                          by=c("stage_now"="stage")) %>% 
                
                mutate(rates=future_pmap(list(stage_now,stage_before),function(stage_now,stage_before){
                    rate_invasion_cal(stage_now,stage_before,
                                      
                                      pbdb %>% 
                                          filter(stage %in% c(stage_now,stage_before)) %>% 
                                          group_by(stage,lat_zone_mid) %>% 
                                          nest() %>% 
                                          ungroup() %>% 
                           
                                          mutate(data=pmap(list(data),function(data2){
                                              data2 %>% 
                                                  group_by(collection_no) %>% 
                                                  nest() %>% 
                                                  ungroup() %>% 
                                                  
                                                  slice(sample(1:nrow(.),min(c(100,nrow(.))),replace=F)) %>% 
                                                  unnest(data)
                                          })) %>% 
                     
                                          unnest(data),
                                      
                                      lat_zone)
                }))
            
            
        })
        
    )


invasion_stage_lat_prob_subsample_time_even <-
    tibble(index=1:5000) %>% 
    mutate(
        
        indices=  future_map(index,function(index){
            
            tibble(stage_now=stage_used$stage[1:(nrow(stage_used)-1)],
                   stage_before=stage_used$stage[2:nrow(stage_used)]) %>% 
                left_join(stage_used %>% select(stage,mean_ma),
                          by=c("stage_now"="stage")) %>% 
                
                mutate(rates=future_pmap(list(stage_now,stage_before),function(stage_now,stage_before){
                    data_use <- 
                        pbdb %>% 
                        filter(stage %in% c(stage_now,stage_before)) %>% 
                        group_by(stage,lat_zone_mid) %>% 
                        nest() %>% 
                        ungroup() %>%
                        
                        mutate(n_occ=map_dbl(data,nrow),
                               n_col=map_dbl(data,~length(unique(.$collection_no)))) 
                    
                    sample_quota <- data_use %>% 
                        group_by(lat_zone_mid) %>% 
                        dplyr::summarise(quota_col=min(n_col),
                                         quota_occ=min(n_occ),
                                         .groups = "drop")
                    
                    rate_invasion_cal(stage_now,stage_before,
                                      
                                      data_use   %>% 
                                          select(-c(n_occ,n_col)) %>%
                                          left_join( sample_quota,by="lat_zone_mid") %>% 
                                          mutate(data=pmap(list(data,quota_col),function(data2,quota_col){
                                              data2 %>% 
                                               
                                                  group_by(collection_no) %>% 
                                                  nest() %>% 
                                                  ungroup() %>% 
                                                  slice(sample(1:nrow(.),quota_col,replace=F)) %>% 
                                                  unnest(data)
                                          })) %>% 
                                          
                                          unnest(data),
                                      
                                      lat_zone)
                }))
            
            
        })
        
    )

invasion_stage_lat_prob_subsample_time_even_mean <- 
    invasion_stage_lat_prob_subsample_time_even  %>% 
    unnest(indices) %>% 
    unnest(rates) %>% 
    group_by(stage_now, stage_before, mean_ma, lat_receive) %>% 
    summarise(across(genus_lat_now_num:invasion_potential_lat_magnitude_abs,
                     list(
                         mean=mean
                         # sd=sd
                     ),na.rm=T
                
                     
    ),
    .groups = "drop")

# quality control
invasion_stage_lat_prob_qc <- tibble(stage_now=stage_used$stage[1:(nrow(stage_used)-1)],
                                     stage_before=stage_used$stage[2:nrow(stage_used)]) %>% 
    left_join(stage_used %>% select(stage,mean_ma),
              by=c("stage_now"="stage")) %>% 
    
    mutate(rates=future_pmap(list(stage_now,stage_before),function(stage_now,stage_before){
        rate_invasion_cal(stage_now,stage_before,pbdb,lat_zone,
                          quality_control=T,qc_ref_limit=10,qc_col_limit=20,qc_occ_limit=40)
    }))


# central line compare between biotic shifs and area
mid_migration <- invasion_stage_lat_prob %>%
    ungroup() %>% 
    filter(type %in% c("genus_in_num" ,
                       "invasion_potential_num")) %>% 
    select(-plots) %>% 
    unnest(data) %>% 
    group_by(type,mean_ma) %>% 
    nest() %>% 
    mutate(peak_position=map(data,function(rates){
        rates %>% 
            summarise(lat_center= sum(value*lat_receive,na.rm = T)/sum(value,na.rm = T)
            ) %>%
            ungroup()
    })) %>% 
    select(-data) %>% 
    unnest(peak_position) %>% 
    ungroup()

mid_migration_sub <- 
    invasion_stage_lat_prob_subsample_mean %>%
    ungroup() %>% 
    filter(type %in% c("Shifting-in genus" ,
                       "Shifting-out genus")) %>% 
    select(-plots) %>% 
    unnest(data) %>% 
    group_by(type,mean_ma) %>% 
    nest() %>% 
    mutate(peak_position=map(data,function(rates){
        rates %>% 
            summarise(lat_center= sum(value*lat_receive,na.rm = T)/sum(value,na.rm = T)
            ) %>%
            ungroup()
    })) %>% 
    select(-data) %>% 
    unnest(peak_position) %>% 
    ungroup()


mid_diff <- 
    mid_migration%>% 
    pivot_wider(names_from = type,values_from = lat_center) %>% 
    left_join(
        latitudinal_area%>%
            group_by(mean_ma, type) %>%
            summarise(
                lat_center = sum(latitude * value) / sum(value),
                .groups = "drop"
            )%>% 
            pivot_wider(names_from = type,values_from = lat_center),
        by="mean_ma"
        
    ) %>% 
    mutate(In=genus_in_num-shelf,
           Out=invasion_potential_num-shelf) 
sub_mid_diff <- 
    mid_migration_sub%>% 
    pivot_wider(names_from = type,values_from = lat_center) %>% 
    left_join(
        latitudinal_area%>%
            group_by(mean_ma, type) %>%
            summarise(
                lat_center = sum(latitude * value) / sum(value),
                .groups = "drop"
            )%>% 
            pivot_wider(names_from = type,values_from = lat_center),
        by="mean_ma"
        
    ) %>% 
    mutate(In=genus_in_num_mean-shelf,
           Out=invasion_potential_num_mean-shelf) 



# latitudinal occupancy
lat_length_scale <- 5
latitudinal_scale_genus <- pbdb %>%
    mutate(lat_zones = cut(paleolat, seq(-90, 90, lat_length_scale), right = FALSE, include.lowest = T)) %>%
    group_by(stage, genus, mean_age) %>%
    summarise(
        n_lat_zone = length(unique(lat_zones)),
        .groups = "drop"
    )
latitudinal_scale_genus_sum <- latitudinal_scale_genus %>%
    group_by(stage, mean_age) %>%
    summarise(
        mean_scale = mean(n_lat_zone),
        ci = CI_estimated(n_lat_zone),
        .groups = "drop"
    ) %>%
    unnest(ci)


# network analyses

edges_lat_invasion <- genus_lat_info %>% 
    select(genus,data) %>% 
    mutate(lat_edges=future_map(data,function(data_now){
        data_now %>% 
            arrange(desc(mean_age)) %>% 
            nest(lat=!mean_age) %>% 
            mutate(lat_lag=lag(lat),
                   mean_age_lag=lag(mean_age)) %>% 
            mutate(   lat_edges_now=pmap(list(lat,lat_lag),function(lat,lat_lag){
                if(!(is.null(lat) | is.null(lat_lag)) ){
                    lat_lag %>% 
                        set_names("lat_source","n_source") %>% 
                        expand_grid(
                            lat%>%
                                anti_join(lat_lag,by="lat_zone_mid") %>%
                                set_names("lat_in","n_in")
                        )
                }
            })
            ) %>% 
            select(mean_age_lag,mean_age, lat_edges_now) %>% 
            unnest(lat_edges_now)
    }))

edges_lat_invasion <- edges_lat_invasion %>% 
    select(genus,lat_edges) %>% 
    unnest(lat_edges) %>%
    select(-lat_edges_now) %>% 
    na.omit() %>% 
    left_join(stage_used %>% select(mean_ma,stage) %>% rename(stage_old=stage),by=c("mean_age_lag"="mean_ma")) %>% 
    left_join(stage_used %>% select(mean_ma,stage) %>% rename(stage_new=stage),by=c("mean_age"="mean_ma")) %>% 
    mutate(lat_sorce_node=paste(stage_old,lat_source,sep="_"),
           lat_in_node=paste(stage_new,lat_in,sep="_")) %>% 
    select(lat_sorce_node,lat_in_node,mean_age_lag,mean_age) %>% 
    count(lat_sorce_node,lat_in_node,mean_age_lag,mean_age)


edges_lat_invasion <- edges_lat_invasion %>% 
    mutate(weight=)


nodes_lat_invasion <- expand_grid(stage_used$stage,lat_zone$lat) %>% 
    transmute(nodes=paste(`stage_used$stage`, `lat_zone$lat`,sep="_"))

nodes_lat_invasion <- nodes_lat_invasion %>% 
    add_column(
        { nodes_lat_invasion %>%   separate(nodes,sep = "_",into = c("stage","lat"))}
    ) %>% 
    mutate(lat=as.numeric(lat)) %>% 
    left_join(stage_used  %>% select(mean_ma,stage),
              by=c("stage"))


net_lat_invasion<-graph_from_data_frame(d=edges_lat_invasion,
                                        vertices = nodes_lat_invasion,
                                        directed = F)

V(net_lat_invasion)$degree <- degree(net_lat_invasion)

# NETWORK cluster

net_lat_invasion<-net_cluster(net_lat_invasion)

net_lat_invasion <- net_lat_invasion_all
net_lat_invasion_all <- net_lat_invasion

net_lat_invasion <- 
    subgraph(net_lat_invasion,
             which(degree(net_lat_invasion)!=0  & !( names(V(net_lat_invasion)) %in% c("Oxfordian_-67.5"  , "Callovian_-82.5") )  )
    )

tibble(cluster_method=c("leiden","louvain","spinglass","fast_greedy")
) %>% 
    mutate(no=1:nrow(.),
           modularity_score=map_dbl(no,function(no){
               
               modularity(net_lat_invasion,
                          get.data.frame(net_lat_invasion, what= c("vertices") ) %>% 
                              select(paste0("cluster",no)) %>% 
                              unname() %>% unlist() 
               )
               
               
           }))


#define active zones

invasion_stage_lat_probs %>% 
    filter(type=="Migrating-out genus") %>% 
    select(type,data) %>% 
    unnest(data) %>% 
    left_join(
        invasion_stage_lat_probs %>% 
            filter(type=="Migrating-out genus") %>% 
            select(type,data) %>% 
            unnest(data)%>% 
            filter(value>10) %>% 
            count(mean_ma) %>% 
            rename(n_t=n)
        ,
        by="mean_ma"
    ) %>% 
    mutate(
        thre1= mean( .$value,na.rm = T ),
        thre2= mean( .$value,na.rm = T ) +std( .$value),
        thre3= mean( .$value,na.rm = T ) +2*std( .$value),
        thre_cond=case_when(
            value>=thre3~2,
            value>=thre2~2,
            value>=thre1~2,
            T~0
        ),
        thre_tag=case_when(
            value>=thre3~"3",
            value>=thre2~"2",
            value>=thre1~"1",
            T~"0"
        )
    ) %>% 
    add_count(mean_ma,thre_cond) %>% 
    filter(n/n_t>0.75) %>%
    filter(thre_cond>0)

invasion_stage_lat_prob_subsample_mean%>% 
    filter(type=="Shifting-out genus") %>% 
    select(type,data) %>% 
    unnest(data) %>% 
    left_join(
        invasion_stage_lat_probs %>% 
            filter(type=="Migrating-out genus") %>% 
            select(type,data) %>% 
            unnest(data)%>% 
            filter(value>10) %>% 
            count(mean_ma) %>% 
            rename(n_t=n)
        ,
        by="mean_ma"
    ) %>% 
    mutate(
        thre1= mean( .$value,na.rm = T ),
        thre2= mean( .$value,na.rm = T ) +std( .$value),
        thre3= mean( .$value,na.rm = T ) +2*std( .$value),
        thre_cond=case_when(
            value>=thre3~2,
            value>=thre2~2,
            value>=thre1~2,
            T~0
        ),
        thre_tag=case_when(
            value>=thre3~"3",
            value>=thre2~"2",
            value>=thre1~"1",
            T~"0"
        )
    ) %>% 
    add_count(mean_ma,thre_cond) %>% 
    filter(n/n_t>0.75) %>%
    filter(thre_cond>0) 




# define active interval by time series

mean_shift_ts <- 
    invasion_stage_lat_probs %>% 
    filter(type=="Migrating-out genus") %>% 
    select(type,data) %>% 
    unnest(data) %>% 
    # filter(value>0) %>% 
    mutate(mean_value=mean(value,na.rm = T),
           mean_sd=sd(value,na.rm = T),
           mean_std=std(value)
    ) %>% 
    
    add_row(
        invasion_stage_lat_probs %>% 
            filter(type=="Migrating-in genus") %>% 
            select(type,data) %>% 
            unnest(data)  %>% 
            # filter(value>0) %>% 
            mutate(mean_value=mean(value,na.rm = T),
                   mean_sd=sd(value),
                   mean_std=std(value)
            )
    ) %>% 
    
    group_by(mean_ma,type) %>% 
    summarise(values=mean(value,na.rm = T),
              sds=sd(value,na.rm = T),
              stds=std(value),
              mean_value=mean(mean_value,na.rm = T),
              mean_sd=mean(mean_sd,na.rm = T),
              mean_std=mean(mean_std),
              .groups = "drop"
    ) %>% 
    group_by(type) %>% 
    nest() %>% 
    ungroup() %>% 
    mutate(
        mean=map_dbl(data,function(data){
            mean(data$values)
        }),
        sd=map_dbl(data,function(data){
            sd(data$values)
        }),
        std=map_dbl(data,function(data){
            std(data$values)
        })        
    ) %>% 
    unnest(data)






#ccm
data_mid_line <- 
    mid_migration%>% 
    add_row(
        latitudinal_area %>%
            group_by(mean_ma, type) %>%
            summarise(
                lat_center = sum(latitude * value) / sum(value),
                .groups = "drop"
            )
    )%>%
    mutate(type=case_when(
        type=="genus_in_num"~"In",
        type=="invasion_potential_num"~"Out",
        type=="genus_in_num_mean"~"In",
        type=="invasion_potential_num_mean"~"Out",
        type=="land"~"Area-land",
        type=="shelf"~"Area-shelf",
        T~ type
    )) %>% 
    pivot_wider(names_from = "type",values_from = "lat_center") %>% 
    na.omit() %>% 
    arrange(desc(mean_ma))

xx <- "Area-shelf"
yy <- "In"
rho_E <- EmbedDimension(dataFrame = data_mid_line, columns = yy, target = yy,
                        lib = "1 94", pred = "1 94", showPlot = TRUE)
E = 8
rho_theta_e = PredictNonlinear(dataFrame = data_mid_line, columns = yy,
                               target = yy, lib = "1 94", pred = "7 87", E = E)

thrips_xmap_maxT <- CCM(dataFrame = data_mid_line, E = E, Tp = 0, columns = yy,
                        target = xx, libSizes = "10 85 1", sample = 300, showPlot = TRUE)

data_ccm <-
    thrips_xmap_maxT %>% 
    as_tibble() %>% 
    left_join(
        data_mid_line %>% select(mean_ma) %>% mutate(LibSize=1:nrow(.)), by = "LibSize"
    ) %>% 
    select(-LibSize) %>% 
    pivot_longer(1:2,names_to = "type",values_to = "value")  %>% 
    mutate(kind="raw")

xx <- "Area-shelf"
yy <- "Out"
rho_E <- EmbedDimension(dataFrame = data_mid_line, columns = yy, target = yy,
                        lib = "1 94", pred = "1 94", showPlot = TRUE)
E = 8
rho_theta_e = PredictNonlinear(dataFrame = data_mid_line, columns = yy,
                               target = yy, lib = "1 94", pred = "7 87", E = E)

thrips_xmap_maxT <- CCM(dataFrame = data_mid_line, E = E, Tp = 0, columns = yy,
                        target = xx, libSizes = "10 85 1", sample = 300, showPlot = TRUE)

data_ccm <- data_ccm %>% 
    add_row(
        thrips_xmap_maxT %>% 
            as_tibble() %>% 
            left_join(
                data_mid_line %>% select(mean_ma) %>% mutate(LibSize=1:nrow(.)), by = "LibSize"
            ) %>% 
            select(-LibSize) %>% 
            pivot_longer(1:2,names_to = "type",values_to = "value")  %>% 
            mutate(kind="raw2")
    )



data_mid_line <- 
    mid_migration_sub%>% 
    add_row(
        latitudinal_area %>%
            group_by(mean_ma, type) %>%
            summarise(
                lat_center = sum(latitude * value) / sum(value),
                .groups = "drop"
            )
    )%>%
    mutate(type=case_when(
        type=="genus_in_num"~"In",
        type=="invasion_potential_num"~"Out",
        type=="genus_in_num_mean"~"In",
        type=="invasion_potential_num_mean"~"Out",
        type=="land"~"Area-land",
        type=="shelf"~"Area-shelf",
        T~ type
    )) %>% 
    pivot_wider(names_from = "type",values_from = "lat_center") %>% 
    na.omit() %>% 
    arrange(desc(mean_ma))


xx <- "Area-shelf"
yy <- "In"
rho_E <- EmbedDimension(dataFrame = data_mid_line, columns = yy, target = yy,
                        lib = "1 94", pred = "1 94", showPlot = TRUE)
E = 9
rho_theta_e = PredictNonlinear(dataFrame = data_mid_line, columns = xx,
                               target = xx, lib = "1 94", pred = "7 87", E = E)

thrips_xmap_maxT <- CCM(dataFrame = data_mid_line, E = E, Tp = 0, columns = yy,
                        target = xx, libSizes = "11 85 1", sample = 300, showPlot = TRUE)


data_ccm <- data_ccm %>% 
    add_row(
        thrips_xmap_maxT %>% 
            as_tibble() %>% 
            left_join(
                data_mid_line %>% select(mean_ma) %>% mutate(LibSize=1:nrow(.)), by = "LibSize"
            ) %>% 
            select(-LibSize) %>% 
            pivot_longer(1:2,names_to = "type",values_to = "value")  %>% 
            mutate(kind="sub")
    )


xx <- "Area-shelf"
yy <- "Out"
rho_E <- EmbedDimension(dataFrame = data_mid_line, columns = yy, target = yy,
                        lib = "1 94", pred = "1 94", showPlot = TRUE)
E = 6
rho_theta_e = PredictNonlinear(dataFrame = data_mid_line, columns = xx,
                               target = yy, lib = "7 87", pred = "7 87", E = E)

thrips_xmap_maxT <- CCM(dataFrame = data_mid_line, E = E, Tp = 0, columns = yy,
                        target =xx, libSizes = "10 85 1", sample = 300, showPlot = TRUE)


data_ccm <- data_ccm %>% 
    add_row(
        thrips_xmap_maxT %>% 
            as_tibble() %>% 
            left_join(
                data_mid_line %>% select(mean_ma) %>% mutate(LibSize=1:nrow(.)), by = "LibSize"
            ) %>% 
            select(-LibSize) %>% 
            pivot_longer(1:2,names_to = "type",values_to = "value")  %>% 
            mutate(kind="sub2")
    )











