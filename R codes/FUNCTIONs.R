clean_dt_fossilbrush <- function(dt,
                                 ranks = c("phylum","class","order","family","genus","species"),
                                 species_col = NULL,
                                 resolve_duplicates = TRUE,
                                 append_suffixes = TRUE,
                                 verbose = TRUE) {

    
    names(dt) <- tolower(names(dt))
    
    present_ranks <- ranks[ranks %in% names(dt)]
    if (length(present_ranks) < 2) {
        stop("Need at least two taxonomic ranks present in dt. Found: ",
             paste(present_ranks, collapse = ", "))
    }
    
    strip_paren <- function(x) {
        x <- as.character(x)          
        x[is.na(x)] <- NA_character_
        x <- str_trim(str_remove(x, "\\s*\\(.*?\\)"))
        x[x == ""] <- NA_character_
        x <- ifelse(grepl("^NO_.*_SPECIFIED$", x), NA_character_, x)
        x
    }
    
    taxon_df <- dt %>% select(all_of(present_ranks))
    
    taxon_df <- taxon_df %>% mutate(across(everything(), as.character))
    
    species_flag <- FALSE
    if (!is.null(species_col) && species_col %in% names(dt)) {
        taxon_df[[species_col]] <- as.character(dt[[species_col]])
        species_flag <- TRUE
    }
    
    check_res <- fossilbrush::check_taxonomy(
        x = taxon_df,
        ranks = present_ranks,
        species = species_flag,
        clean_name = TRUE,
        resolve_duplicates = resolve_duplicates,
        append = append_suffixes,
        report = TRUE,
        verbose = verbose
    )
    
    cleaned_taxa <- if (is.data.frame(check_res)) check_res else check_res$data
    
    non_tax_cols <- setdiff(names(dt), present_ranks)
    cleaned_full <- bind_cols(cleaned_taxa, dt %>% select(all_of(non_tax_cols)))
    
    list(cleaned = cleaned_full, report = check_res)
}


rate_invasion_cal <- function(stage_now,stage_before,pbdb,lat_zone,
                              quality_control=F,qc_ref_limit=1,qc_col_limit=1,qc_occ_limit=1){
    
    pbdb_now <- pbdb %>% dplyr::filter(stage==stage_now)
    pbdb_before <- pbdb %>% dplyr::filter(stage==stage_before)
    
    
    lat_rates <- lat_zone %>% 
        mutate(stage_now=stage_now,
               stage_before=stage_before,
               genus_lat_now=future_pmap(list(lat1,lat2),function(lat1_now,lat2_now){
                   pbdb_now %>% 
                       filter(paleolat>=lat1_now & paleolat<=lat2_now) 
               }),
               genus_lat_before=future_pmap(list(lat1,lat2),function(lat1_now,lat2_now){
                   pbdb_before %>% 
                       filter(paleolat>=lat1_now & paleolat<=lat2_now) 
               })
        )
    
    if(quality_control){
        lat_rates <- lat_rates %>% 
            mutate(across(genus_lat_now:genus_lat_before,
                          
                          list(
                              n_ref=~map_dbl(.x,~length(unique(.x$reference_no)) ),
                              n_col=~map_dbl(.x,~length(unique(.x$collection_no)) ),
                              n_occ=~map_dbl(.x,~length(unique(.x$occurrence_no)) )
                          )  ,
                          .names = "{.fn}_{col}"
            )) %>% 
            mutate(
                genus_lat_now=case_when(
                    ( ( n_ref_genus_lat_now<qc_ref_limit) | 
                          (n_col_genus_lat_now<qc_col_limit) | 
                          (n_occ_genus_lat_now<qc_occ_limit)) ~list( pbdb %>% slice(0)),
                    T~genus_lat_now
                ),
                genus_lat_before=case_when(
                    ( ( n_ref_genus_lat_before<qc_ref_limit) | 
                          (n_col_genus_lat_before<qc_col_limit) | 
                          (n_occ_genus_lat_before<qc_occ_limit)) ~ list(pbdb %>% slice(0)),
                    T~genus_lat_before
                )
            )%>% 
            select(-c(n_ref_genus_lat_now:n_occ_genus_lat_before))
        
    }
    
    
    lat_rates <- lat_rates %>% 
        mutate(
            genus_lat_now=future_pmap(list(genus_lat_now),function(genus_lat_now){
                genus_lat_now %>% 
                    select(genus) %>% 
                    dplyr::count(genus)
            }),
            genus_lat_before=future_pmap(list(genus_lat_before),function(genus_lat_before){
                genus_lat_before %>% 
                    select(genus) %>% 
                    dplyr::count(genus)
            })
        )
    
    
    
    
    
    
    lat_rates <- lat_rates %>% 
        mutate(
            genus_in =future_pmap(list(genus_lat_now,genus_lat_before),function(genus_lat_now,genus_lat_before){
                intersect( setdiff((genus_lat_now %>% select(genus)),
                                   (genus_lat_before %>% select(genus)) ),
                           (pbdb_before %>% distinct(genus)))  %>% 
                    left_join(genus_lat_now,by="genus")

            })
        )
    
    lat_rates <- lat_rates %>% 
        mutate(
            location_source =future_pmap(list(genus_in),function(genus_in_now){
                
                lat_rates %>% mutate(source_genus=
                                         map(genus_lat_before,function(genus_lat_before){
                                             genus_in_now %>% distinct(genus)%>% #as_tibble()%>%
                                                 intersect(genus_lat_before%>% distinct(genus)  ) %>% 
                                                 left_join(genus_lat_before%>% distinct(genus,n) ,by = "genus")# %>% nrow()
                                         }),
                                     source_n=map_dbl(source_genus,nrow)) %>% 
                    select(lat,lat1,lat2,source_genus,source_n)# %>% unnest(source_n)
                
                
            })
        )
    
    
    
    lat_rates <-   lat_rates %>%
        rename(lat_receive=lat) %>% 
        mutate(
            genus_lat_now_num=
                map_dbl(genus_lat_now,nrow),
            genus_lat_before_num=
                map_dbl(genus_lat_before,nrow),
            genus_in_num=
                map_dbl(genus_in,nrow),
            genus_in_large_amount_num=
                map_dbl(genus_in,function(genus_in){
                    genus_in %>% filter(n>1) %>% nrow()
                }),
            source_lat_num=
                map_dbl(location_source,function(location_source){
                    location_source %>% filter(source_n>0) %>% nrow()
                }),
            invasion_ratio=genus_in_num/(genus_lat_now_num+genus_lat_before_num)*2
        ) %>% select(-genus_lat_before_num) %>% 
        mutate(
            invasion_potential_num=
                map_dbl(.x=location_source,
                        .f = ~sum(.x$source_n)
                ),
            
            invasion_potential_large_amount_num=
                map_dbl(.x=location_source,
                        .f = function(location_source){
                            location_source %>% 
                                select(source_genus) %>% 
                                unnest(source_genus) %>% 
                                filter(n>1) %>% 
                                nrow()
                        }
                ),
            
            invasion_potential_occ_num=
                map_dbl(.x=location_source,
                        .f = function(location_source){
                            source_genus_all <-  location_source %>% 
                                select(source_genus) %>% 
                                unnest(source_genus)
                            sum(source_genus_all$n)
                            
                        }
                ),
            
            
            invasion_potential_lat_magnitude=
                map2_dbl(.x=location_source,
                         .y=lat_receive,
                         .f = ~sum((.x$lat-.y)/lat_length*.x$source_n)
                ),
            
            invasion_potential_lat_magnitude_abs=
                map2_dbl(.x=location_source,
                         .y=lat_receive,
                         .f = ~sum(abs(.x$lat-.y)/lat_length*.x$source_n)
                )
            
            
        )
    
    lat_rates %>% 
        select(-c(lat1:location_source))

    
    
}



rate_emigration_cal <- function(stage_now,stage_before,pbdb,lat_zone){
    
    pbdb_now <- pbdb %>% dplyr::filter(stage==stage_now)
    pbdb_before <- pbdb %>% dplyr::filter(stage==stage_before)
    
    lat_rates <- lat_zone %>% 
        mutate(stage_now=stage_now,
               stage_before=stage_before,
               genus_lat_now=future_pmap(list(lat1,lat2),function(lat1,lat2){
                   pbdb_now %>% filter(paleolat>=lat1 & paleolat<=lat2) %>% select(genus) %>% count(genus)
               }),
               genus_lat_before=future_pmap(list(lat1,lat2),function(lat1,lat2){
                   pbdb_before %>% filter(paleolat>=lat1 & paleolat<=lat2) %>% select(genus) %>% count(genus)
               })
        )
    
    lat_rates <- lat_rates %>% 
        mutate(
            genus_out =future_pmap(list(genus_lat_now,genus_lat_before),function(genus_lat_now,genus_lat_before){
                
                intersect( setdiff((genus_lat_before  %>% select(genus)),
                                   (genus_lat_now %>% select(genus)) ),
                           (pbdb_now %>% distinct(genus)))  %>% 
                    left_join(genus_lat_before,by="genus")
   
            })
        )
    
    lat_rates <- lat_rates %>% 
        mutate(
            location_source =future_pmap(list(genus_out),function(genus_out_now){
                
                lat_rates %>% mutate(source_genus=
                                         map(genus_lat_now,function(genus_lat_now){
                                             genus_out_now %>% distinct(genus)%>% #as_tibble()%>%
                                                 intersect(genus_lat_now%>% distinct(genus)  ) %>% 
                                                 left_join(genus_lat_now%>% distinct(genus,n) ,by = "genus")# %>% nrow()
                                         }),
                                     source_n=map_dbl(source_genus,nrow)) %>% 
                    select(lat,lat1,lat2,source_genus,source_n)# %>% unnest(source_n)
                
                
            })
        )
    
    
    
    lat_rates <-   lat_rates %>%
        rename(lat_receive=lat) %>% 
        mutate(
            genus_lat_now_num=
                map_dbl(genus_lat_now,nrow),
            genus_lat_before_num=
                map_dbl(genus_lat_before,nrow),
            genus_out_num=
                map_dbl(genus_out,nrow),
            genus_out_large_amount_num=
                map_dbl(genus_out,function(genus_out){
                    genus_out %>% filter(n>1) %>% nrow()
                }),
            source_lat_num=
                map_dbl(location_source,function(location_source){
                    location_source %>% filter(source_n>0) %>% nrow()
                }),
            emigration_ratio=genus_out_num/(genus_lat_now_num+genus_lat_before_num)*2
        ) %>% select(-genus_lat_before_num) %>% 
        mutate(
            emigration_potential_num=
                map_dbl(.x=location_source,
                        .f = ~sum(.x$source_n)
                ),
            
            emigration_potential_large_amount_num=
                map_dbl(.x=location_source,
                        .f = function(location_source){
                            location_source %>% 
                                select(source_genus) %>% 
                                unnest(source_genus) %>% 
                                filter(n>1) %>% 
                                nrow()
                        }
                ),
            
            emigration_potential_occ_num=
                map_dbl(.x=location_source,
                        .f = function(location_source){
                            source_genus_all <-  location_source %>% 
                                select(source_genus) %>% 
                                unnest(source_genus)
                            sum(source_genus_all$n)
                            
                        }
                ),

            emigration_potential_lat_magnitude=
                map2_dbl(.x=location_source,
                         .y=lat_receive,
                         .f = ~sum((.x$lat-.y)/lat_length*.x$source_n)
                ),
            
            emigration_potential_lat_magnitude_abs=
                map2_dbl(.x=location_source,
                         .y=lat_receive,
                         .f = ~sum(abs(.x$lat-.y)/lat_length*.x$source_n)
                )
            
            
        )
    
    lat_rates %>% 
        select(-c(lat1:location_source))
    
}

net_cluster<-function(net){
    net_cluster1<-cluster_leiden(net,objective_function = "CPM",resolution_parameter = 0.1,weights = E(net)$n)
    
    net_cluster2<-cluster_louvain(net,weights = E(net)$n)
    net_cluster3<-cluster_spinglass(net,spins = 7,weights = E(net)$n)
    net_cluster4<-cluster_fast_greedy(net,weights = E(net)$n)
    # cluster_spinglass(karate)
    
    V(net)$cluster1<-net_cluster1$membership
    V(net)$cluster2<-net_cluster2$membership
    V(net)$cluster3<-net_cluster3$membership
    V(net)$cluster4<-net_cluster4$membership
    net
}

net_cluster_score <- function(net,methods_use){
    tibble(
        method_use=methods_use,
        score=map_dbl(method_use,function(method_use){
            result_cluster <- get(paste0("cluster_",method_use))(net,weights = E(net)$n)
            modularity(net,membership(result_cluster))
        })
    )
}

f_test <- function(net_lat_invasion,cluster_use){
    tibble(node=V(net_lat_invasion)$name,
           cluster= get.data.frame(net_lat_invasion, what= c("vertices") ) %>% select({{cluster_use}}) %>% unname() %>% unlist() )
    
}

find_active_lat_prepare <- function(data,type_use="Migrating-out genus"){
    data %>% 
        filter(type == type_use )%>% 
        select(type,data) %>% 
        unnest(data) %>% 
        inner_join(
            data_valid_lat ,
            by=c("stage_now","lat_receive")
        ) %>% 
        left_join(
            data %>% 
                filter(type == type_use ) %>% 
                select(type,data) %>% 
                unnest(data)%>% 
                filter(value>0) %>% 
                count(mean_ma) %>% 
                rename(n_t=n)
            ,
            by="mean_ma"
        )
}

find_active_lat <- function(datas,thre=c("1","2","3")){
    datas %>% 
        mutate(
            thre1= mean( .$value,na.rm = T ),
            thre2= mean( .$value,na.rm = T ) +sd( .$value),
            thre3= mean( .$value,na.rm = T ) +2*sd( .$value),
            thre_tag=case_when(
                value>=thre3~"3",
                value>=thre2~"2",
                value>=thre1~"1",
                T~"0"
            ),
            thre_cond=case_when(
                thre_tag %in% thre ~ 2,
                T~0
            )
        ) %>% 
        add_count(mean_ma,thre_cond) %>% 
        filter(n/n_t>0.66) %>%
        filter(thre_cond>0 & thre_tag %in% thre) %>% 
        select(type,mean_ma,lat_receive,stage_length) 
}

abs_lat_mg <- function(stage_now,stage_before,pbdb,lat_zone){
    
    pbdb_now <- pbdb %>% dplyr::filter(stage==stage_now)
    pbdb_before <- pbdb %>% dplyr::filter(stage==stage_before)
    
    lat_rates <- lat_zone %>% 
        mutate(stage_now=stage_now,
               stage_before=stage_before,
               genus_lat_now=pmap(list(lat1,lat2),function(lat1_now,lat2_now){
                   pbdb_now %>% filter(paleolat>=lat1_now & paleolat<=lat2_now) %>% select(genus) %>% count(genus)
               }),
               genus_lat_before=pmap(list(lat1,lat2),function(lat1_now,lat2_now){
                   pbdb_before %>% filter(paleolat>=lat1_now & paleolat<=lat2_now) %>% select(genus) %>% count(genus)
               })
        )
    
    lat_rates <- lat_rates %>% 
        mutate(
            genus_in =pmap(list(genus_lat_now,genus_lat_before),function(genus_lat_now,genus_lat_before){
                intersect( setdiff((genus_lat_now %>% select(genus)),
                                   (genus_lat_before %>% select(genus)) ),
                           (pbdb_before %>% distinct(genus)))  %>% 
                    left_join(genus_lat_now,by="genus")
        
            })
        )
    
    lat_rates <- lat_rates %>% 
        mutate(
            location_source =pmap(list(genus_in),function(genus_in_now){
                
                lat_rates %>% mutate(source_genus=
                                         map(genus_lat_before,function(genus_lat_before){
                                             genus_in_now %>% distinct(genus)%>% #as_tibble()%>%
                                                 intersect(genus_lat_before%>% distinct(genus)  ) %>% 
                                                 left_join(genus_lat_before%>% distinct(genus,n) ,by = "genus")# %>% nrow()
                                         }),
                                     source_n=map_dbl(source_genus,nrow)) %>% 
                    select(lat,lat1,lat2,source_genus,source_n)# %>% unnest(source_n)
                
                
            })
        )
    
    
    
    lat_rates <-   lat_rates %>%
        rename(lat_receive=lat) %>% 
        mutate(
            genus_lat_now_num=
                map_dbl(genus_lat_now,nrow),
            genus_lat_before_num=
                map_dbl(genus_lat_before,nrow),
            genus_in_num=
                map_dbl(genus_in,nrow),
            genus_in_large_amount_num=
                map_dbl(genus_in,function(genus_in){
                    genus_in %>% filter(n>1) %>% nrow()
                }),
            source_lat_num=
                map_dbl(location_source,function(location_source){
                    location_source %>% filter(source_n>0) %>% nrow()
                }),
            invasion_ratio=genus_in_num/(genus_lat_now_num+genus_lat_before_num)*2
        ) %>% 
        mutate(
            
            
            
            invasion_potential_ab_lat_magnitude=
                map2_dbl(.x=location_source,
                         .y=lat_receive,
                         .f = ~sum((abs(.x$lat)-abs(.y))/lat_length*.x$source_n)/sum(.x$source_n)
                )
            
            
            
        ) %>% select(-genus_lat_before_num)
    
    
    lat_rates %>% 
        select(-c(lat1:location_source))
    
    
    
}


list_marine_env <- c("basin reef","basinal (carbonate)", "basinal (siliceous)", "basinal (siliciclastic)", "carbonate indet.",
                     "coastal indet.", "deep-water indet.", "deep subtidal indet.", "deep subtidal ramp", "deep subtidal shelf",
                     "delta front", "estuary/bay", "fissure fill", "foreshore", "interdistributary bay", "intrashelf/intraplatform reef",
                     "lagoonal", "lagoonal/restricted shallow subtidal", "marginal marine indet.", "marine indet.", "offshore",
                     "offshore indet.", "offshore ramp", "offshore shelf", "open shallow subtidal", "paralic indet.", "perireef or subreef",
                     "peritidal", "platform/shelf-margin reef", "prodelta", "reef, buildup or bioherm", "sand shoal", "shallow subtidal indet.",
                     "shoreface", "slope", "slope/ramp reef", "submarine fan", "transition zone/lower shoreface")
terrestrial <- c("delta plain"   ,                    "alluvial fan",              "terrestrial indet."   ,    
                 "\"channel\""    ,           "lacustrine - large" ,       "fluvial indet." ,           "pond" ,                    
                 "fine channel fill"  ,       "fluvial-lacustrine indet." ,"wet floodplain"   ,         "crevasse splay"  ,         
                 "lacustrine - small"  ,      "lacustrine indet.",         "karst indet."  ,            "mire/swamp" ,              
                 "sinkhole"    ,              "dry floodplain"    ,        "\"floodplain\""    ,        "cave" ,                    
                 "channel lag"   ,            "fluvial-deltaic indet."  ,  "coarse channel fill"  ,     "deltaic indet."  ,         
                 "eolian indet."   ,          "dune" ,                     "spring"    ,                "loess"  ,                  
                 "levee"      ,               "crater lake"         ,      "tar"          ,             "lacustrine delta front" ,  
                 "interdune"     ,            "lacustrine deltaic indet.", "glacial"     ,              "lacustrine delta plain")