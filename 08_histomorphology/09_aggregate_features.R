#!/usr/bin/env Rscript
source("08_histomorphology/functions/setup.R")


slides_df <- read.table(paths$slides_metadata, sep = "\t", header = T, stringsAsFactors = F)

#' collecting features
# global cell type count
glob_num_dir <- paths$cell_counts

glob_num = list()

for (s in slides_df$slide_name ){

     s_f = file.path(glob_num_dir, paste0(s, ".csv"))
     if (file.exists(s_f) ){
 	s_stat <- read.table(s_f, header = T, stringsAsFactors = F, sep = ",")
	s_stat$slide = s

	glob_num[[s]] <- s_stat
     } else {
         message("Missing feature file: ", s_f)
     }
}

glob_num <- do.call("rbind", glob_num)

glob_num$rna <- slides_df$rna[match(glob_num$slide, slides_df$slide_name) ]

saveRDS(glob_num, file = int_file("glob_num.RDS"))

# collagen entropy
collagen_dir <- paths$collagen

collagen_stats = list()

for (s in slides_df$slide_name ){

     s_f = file.path(collagen_dir, paste0(s, ".csv"))

     if (file.exists(s_f) ){
 	s_stat <- read.table(s_f, header = T, stringsAsFactors = F, sep = ",")
	s_stat$slide = s
	collagen_stats[[s]] <- s_stat
     } else {
         message("Missing feature file: ", s_f)
     }
}

collagen_stats <- do.call("rbind", collagen_stats)

collagen_stats$rna <- slides_df$rna[match(collagen_stats$slide, slides_df$slide_name) ]

saveRDS(collagen_stats, file = int_file("collagen_stats.RDS"))

# chromatin-clumping
chrom_clump_dir <- paths$nuclear_texture

chrom_clump_stats = list()

for (s in slides_df$slide_name ){

     s_f = file.path(chrom_clump_dir, paste0(s, ".csv"))

     if (file.exists(s_f) ){
 	s_stat <- read.table(s_f, header = T, stringsAsFactors = F, sep = ",")
	s_stat$slide = s
	chrom_clump_stats[[s]] <- s_stat
     } else {
         message("Missing feature file: ", s_f)
     }
}

chrom_clump_stats <- do.call("rbind", chrom_clump_stats)

chrom_clump_stats$rna <- slides_df$rna[match(chrom_clump_stats$slide, slides_df$slide_name) ]

saveRDS(chrom_clump_stats, file = int_file("chrom_clump_stats.RDS"))


# local density
local_dens_dir <- paths$local_proportions

local_dens_type <- unique(gsub("^.*-|\\.csv", "", list.files(local_dens_dir, pattern = "\\.csv") ) )

local_dens_stats = list()

for (s in slides_df$slide_name ){

    for (t in local_dens_type){

	s_f = file.path(local_dens_dir, paste0(s, "-", t, ".csv"))

        if (file.exists(s_f) ){
           s_stat <- read.table(s_f, header = T, stringsAsFactors = F, sep = ",")
           s_stat$slide = s
	   s_stat$type = t
           local_dens_stats[[paste0(s, "_", t)]] <- s_stat
        }else{
	print(s_f)
	}
    }
}

local_dens_stats <- do.call("rbind", local_dens_stats)

local_dens_stats$rna <- slides_df$rna[match(local_dens_stats$slide, slides_df$slide_name) ]

saveRDS(local_dens_stats, file = int_file("local_dens_stats.RDS"))

