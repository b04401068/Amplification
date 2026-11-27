#first ../results
#Part1 cBioPortal data extraction
#I have already deposited the files on code ocean capsule
#running these codes may exceed run time limit.
#cBioPortal data extraction
if(FALSE)
{
	cbio <- cBioPortal()
	studies <- getStudies(cbio, buildReport = TRUE)
	print(head(studies))
	acc <- cBioPortalData(api = cbio, by = "hugoGeneSymbol", studyId = "acc_tcga",
		    #genePanelId = "IMPACT341",
			#      geneID = 'TP53',
		    molecularProfileIds = c("acc_tcga_linear_CNA")
		)
	print(acc)
}

#Study igc get data
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	print(head(mat))
	study <- mat[,'studyId']
	for( i in study[1])
	{
		print(i)
		file <- downloadStudy(i, ask = FALSE)
		print(file)
		file_dir <- untarStudy(file, tempdir())
		print(file_dir)
		tmp <- loadStudy(file_dir)
		print(tmp)
		if(FALSE)
		{
		cna <- tmp[['cna']]
		print(head(cna))
		saveRDS(cna, file = paste0('../data/R_data/',i,'_cna.rds'))
		mRNA <- tmp[['mrna_illumina_microarray_zscores_ref_diploid_samples']]
		print(head(mRNA))
		saveRDS(mRNA, file = paste0('../data/R_data/',i,'_mRNA.rds'))
		}
	}
}

#Study igc save data
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	print(head(mat))
	study <- mat[,'studyId']
	for( i in study[1])
	{
		if(TRUE)
		{
		cna <- readRDS(file = paste0('../data/R_data/',i,'_cna.rds'))
		cna <-assays(cna)
		print(cna)
		write.table( cna , file = paste0('../data/R_data/',i,'_cna.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		}
		mRNA <- readRDS(file = paste0('../data/R_data/',i,'_mRNA.rds'))
		mRNA <-assays(mRNA)
		print(mRNA)
		write.table( mRNA , file = paste0('../data/R_data/',i,'_mRNA.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
	}
}

#Study ctpac read data and save data
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	print(head(mat))
	study <- mat[,'studyId']
	for( i in study[2])
	{
		print(i)
		file <- downloadStudy(i, ask = FALSE)
		print(file)
		file_dir <- untarStudy(file, tempdir())
		print(file_dir)
		tmp <- loadStudy(file_dir)
		print(tmp)
		if(FALSE)
		{
		cna <- tmp[['cna']]
		print(head(cna))
		cna <-assays(cna)
		print(cna)
		write.table( cna , file = paste0('../data/R_data/',i,'_cna.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		mRNA <- tmp[['mrna_seq_fpkm_zscores_ref_all_samples']]
		print(head(mRNA))
		mRNA <-assays(mRNA)
		print(mRNA)
		write.table( mRNA , file = paste0('../data/R_data/',i,'_mRNA.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		}
	}
}


#Study mbc read data and save data
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	#print(head(mat))
	study <- mat[,'studyId']
	for( i in study[3])
	{
		print(i)
		file <- downloadStudy(i, ask = FALSE)
		print(file)
		file_dir <- untarStudy(file, tempdir())
		print(file_dir)
		tmp <- loadStudy(file_dir)
		print(tmp)
		if(FALSE)
		{
		cna <- tmp[['cna']]
		print(head(cna))
		cna <-assays(cna)
		print(cna)
		write.table( cna , file = paste0('../data/R_data/',i,'_cna.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		mRNA <- tmp[['mrna_seq_v2_rsem_zscores_ref_all_samples']]
		print(head(mRNA))
		mRNA <-assays(mRNA)
		print(mRNA)
		write.table( mRNA , file = paste0('../data/R_data/',i,'_mRNA.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		}
	}
}


#Study metabric read data
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	#print(head(mat))
	study <- mat[,'studyId']
	for( i in study[5])
	{
		print(i)
		file <- downloadStudy(i, ask = FALSE)
		print(file)
		file_dir <- untarStudy(file, tempdir())
		print(file_dir)
		tmp <- loadStudy(file_dir)
		print(tmp)
		if(FALSE)
		{
		cna <- tmp[['cna']]
		print(head(cna))
		saveRDS(cna, file = paste0('../data/R_data/',i,'_cna.rds'))
		mRNA <- tmp[['mrna_illumina_microarray_zscores_ref_diploid_samples']]
		print(head(mRNA))
		saveRDS(mRNA, file = paste0('../data/R_data/',i,'_mRNA.rds'))
		}
	}
}

#Study metabric output csv
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	print(head(mat))
	study <- mat[,'studyId']
	for( i in study[4])
	{
		if(FALSE)
		{
		cna <- readRDS(file = paste0('../data/R_data/',i,'_cna.rds'))
		cna <-assays(cna)
		print(cna)
		write.table( cna , file = paste0('../data/R_data/',i,'_cna.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		}
		mRNA <- readRDS(file = paste0('../data/R_data/',i,'_mRNA.rds'))
		mRNA <-assays(mRNA)
		print(mRNA)
		write.table( mRNA , file = paste0('../data/R_data/',i,'_mRNA.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
	}
}

#Study TCGA read and save data
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	print(head(mat))
	study <- mat[,'studyId']
	for( i in study[4])
	{
		print(i)
		file <- downloadStudy(i, ask = FALSE)
		print(file)
		file_dir <- untarStudy(file, tempdir())
		print(file_dir)
		tmp <- loadStudy(file_dir)
		print(tmp)
		if(FALSE)
		{
		cna <- tmp[['cna']]
		print(head(cna))
		saveRDS(cna, file = paste0('../data/R_data/',i,'_cna.rds'))
		mRNA <- tmp[['mrna_seq_v2_rsem_zscores_ref_diploid_samples']]
		print(head(mRNA))
		saveRDS(mRNA, file = paste0('../data/R_data/',i,'_mRNA.rds'))
		mRNA <- tmp[['mrna_seq_v2_rsem']]
		print(head(mRNA))
		saveRDS(mRNA, file = paste0('../data/R_data/',i,'_mRNA_RSEM.rds'))
		}
	}
}

#Study TCGA output csv
if(FALSE)
{
	library(cBioPortalData)
	library(AnVIL)
	mat <- read.csv( paste('../data/study_breast.tsv'),sep='\t',row.names = 1);
	mat <- mat[mat[,'select']==1,]
	print(head(mat))
	study <- mat[,'studyId']
	for( i in study[4])
	{
		if(FALSE)
		{
		cna <- readRDS(file = paste0('../data/R_data/',i,'_cna.rds'))
		cna <-assays(cna)
		print(cna)
		write.table( cna , file = paste0('../data/R_data/',i,'_cna.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		mRNA <- readRDS(file = paste0('../data/R_data/',i,'_mRNA.rds'))
		mRNA <-assays(mRNA)
		print(mRNA)
		write.table( mRNA , file = paste0('../data/R_data/',i,'_mRNA.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
		}
		mRNA <- readRDS( file = paste0('../data/R_data/',i,'_mRNA_RSEM.rds'))
		mRNA <-assays(mRNA)
		print(mRNA)
		write.table( mRNA , file = paste0('../data/R_data/',i,'_mRNA_rsem.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
	}
}

#Study TCGA GDC for differential expression analysis
if(FALSE)
{
	library(TCGAbiolinks)
	library(SummarizedExperiment)
# Gene expression aligned against hg19.
query <- GDCquery(project = "TCGA-BRCA",
                           data.category = "Transcriptome Profiling",
                           data.type = "Gene Expression Quantification",
			   sample.type = "Primary Tumor"
                           #platform = "Illumina", 
                           #file.type  = "results",
                           #experimental.strategy = "RNA-Seq",
                           #legacy = TRUE)
			   )
#GDCdownload(query, method = "api", files.per.chunk = 100)
expdat <- GDCprepare(query = query, save = FALSE)
BRCAMatrix <- assay(expdat,"unstranded") 
saveRDS(BRCAMatrix,'../data/R_data/gdc_brca_rsem_ec.rds') 
#expdat <- GDCprepare(query = query, save = TRUE, save.filename = "brca.hg38.rda")
}

if(FALSE)
{
TCGA <- readRDS('../data/R_data/gdc_brca_rsem_ec.rds') 
print(head(TCGA))
write.table( TCGA , file = paste0('../data/R_data/gdc_tcga_brca_rsem.tsv'),quote = F,row.names = T,col.names = T,sep = '\t')
}

if(FALSE)
{
	library(TCGAbiolinks)
# Gene expression aligned against hg19.
query <- GDCquery(project = "TCGA-BRCA",
		  legacy = TRUE,
                           data.category = "Gene expression",
                           data.type = "Gene expression quantification",
                           platform = "Illumina HiSeq",
                           file.type = "results",
                           experimental.strategy = "RNA-Seq")
#GDCdownload(query, method = "api", files.per.chunk = 100)
expdat <- GDCprepare(query = query, save = TRUE, save.filename = "brca.hg19.rda")
}


#these codes that are marked False can not be run on code ocean due to limited space and run time
#part 2 diff expresion
#deseq2
if(FALSE)
{
	mat <- read.csv( paste('../data/R_data/normal_tissue_gdc.tsv'),sep='\t',row.names = 1);
	saveRDS(mat, '../data/R_data/normal_tissue_gdc.rds')
}

#differential expression of each tissue
if(FALSE)
{
library(DESeq2)
library(readr)

expr <-	readRDS('../data/R_data/normal_tissue_gdc.rds')
sample_info <- read.csv("data/R_data/normal_tissue_info_gdc.tsv", sep = '\t', row.names = 1)  # Or use readRDS if already serialized
#rownames(sample_info) <- sample_info$sample_id
# Set tissue as a factor with reference = "breast_cancer"
sample_info$tissue <- factor(sample_info$tissue)
sample_info$tissue <- relevel(sample_info$tissue, ref = "Breast_Cancer")


	# Get all tissue types except breast_cancer
tissue_levels <- unique(sample_info$tissue)
tissue_levels <- setdiff(tissue_levels, "Breast_Cancer")

# Loop over tissues, compare each to breast_cancer
for (tissue in tissue_levels) {
  cat("Running DE for:", tissue, "vs breast_cancer\n")

  # Subset samples for this comparison
  samples_subset <- sample_info$tissue %in% c("Breast_Cancer", tissue)
  sub_sample_info <- sample_info[samples_subset, ]
  sub_expr <- expr[, rownames(sub_sample_info)]

  # Set tissue as factor with breast_cancer as reference
  sub_sample_info$tissue <- factor(sub_sample_info$tissue, levels = c("Breast_Cancer", tissue))

  # Construct DESeq2 object
  dds_sub <- DESeqDataSetFromMatrix(countData = sub_expr,
                                    colData = sub_sample_info,
                                    design = ~ tissue)

  # Filter low-count genes
  keep <- rowSums(counts(dds_sub)) >= 10
  dds_sub <- dds_sub[keep, ]

  # Run DESeq only on this subset
  dds_sub <- DESeq(dds_sub)

  # Get results: tissue vs breast_cancer
  res <- results(dds_sub, contrast = c("tissue", tissue, "Breast_Cancer"))
  res <- res[order(res$padj), ]

  # Save results
  out_file <- paste0("data/R_data/deseq/DE_", tissue, "_vs_Breast_Cancer_gdc.csv")
  write.csv(as.data.frame(res), file = out_file)

  cat("Saved:", out_file, "\n")
}
}

#the figure generation can be run on code ocean
#generating figures
# putting all four together
if(TRUE)
{
	library(karyoploteR)
	library(biomaRt)
	library(GenomicRanges)
	library(BSgenome.Hsapiens.UCSC.hg19)
	Hsapiens <- BSgenome.Hsapiens.UCSC.hg19

	# ---- Load Data ----
	cna_data <- read.csv('../data/R_data/CNA_freq_subtype_fisher.csv', check.names = FALSE)

	# ---- Get gene coordinates using biomaRt ----
	mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", GRCh = 37)
	gene_coords <- getBM(
	  attributes = c("hgnc_symbol", "chromosome_name", "start_position", "end_position"),
	  filters = "hgnc_symbol",
	  values = cna_data$gene,
	  mart = mart
	)

	# ---- Merge & Clean ----
	cna_annotated <- merge(cna_data, gene_coords, by.x = "gene", by.y = "hgnc_symbol")
	cna_annotated <- subset(cna_annotated, chromosome_name %in% c(1:22, "X"))
	cna_annotated$chr <- paste0("chr", cna_annotated$chromosome_name)
	cna_annotated$midpoint <- round((cna_annotated$start_position + cna_annotated$end_position) / 2)

	# ---- PDF Output ----
	pdf("../results/Fig_1_A_karyoplot_bar_subtype_all_increased_font.pdf", width = 20, height = 13)

	# ---- Plot Setup ----
	# Increased global/main title text size (cex = 2.0)
	kp <- plotKaryotype(
	  genome = "hg19",
	  chromosomes = paste0("chr", c(1:22, "X")),
	  plot.type = 4,
	  cex = 2.0,
	  labels.plotter = NULL,
	  main = "Breast Cancer CNA Frequency by Subtype"
	)
	kpAddCytobands(kp)
	
	# Increased chromosome label size (cex = 1.4)
	kpAddChromosomeNames(kp, cex = 1.4)

	# ---- Shared Scale ----
	baseline <- 0.5
	track_height <- 0.22       # height per CNA track
	track_spacing <- 0.03      # space between tracks
	max_freq <- 0.4

	# ---- Plot Tracks ----
	tracks <- c("All", "ER+", "HER2+", "TNBC")
	patient_num <- c('3970', '2474', '712', '632')
	for (i in seq_along(tracks)) {
	  sub <- tracks[i]

	  if (sub == "All") {
	    amp_y <- cna_annotated$All_amp_freq
	    del_y <- -cna_annotated$All_del_freq
	    amp_colors <- "red"
	    del_colors <- "blue"
	    label_data <- cna_annotated
	  } else {
	    amp_freq_col <- paste0(sub, "_amp_freq")
	    del_freq_col <- paste0(sub, "_del_freq")
	    amp_fdr_col <- paste0(sub, "_amp_FDR")
	    del_fdr_col <- paste0(sub, "_del_FDR")

	    label_data <- cna_annotated[!is.na(cna_annotated[[amp_freq_col]]) & !is.na(cna_annotated[[del_freq_col]]), ]

	    amp_y <- label_data[[amp_freq_col]]
	    del_y <- -label_data[[del_freq_col]]
	    amp_sig <- label_data[[amp_fdr_col]] < 0.0001
	    del_sig <- label_data[[del_fdr_col]] < 0.0001

	    amp_colors <- ifelse(amp_sig, "darkred", "red")
	    del_colors <- ifelse(del_sig, "black", "blue")
	  }

	  # Define vertical track boundaries
	  total_track <- track_height + track_spacing
	  r1 <- 1 - (i - 1) * total_track
	  r0 <- r1 - track_height
	  y_center <- (r0 + r1) / 2

	  # Plot amplifications
	  kpSegments(kp,
	    chr = label_data$chr,
	    x0 = label_data$midpoint,
	    x1 = label_data$midpoint,
	    y0 = y_center,
	    y1 = y_center + 0.5 * amp_y / max_freq / 4 / 0.25 * 0.22,
	    col = amp_colors
	  )

	  # Plot deletions
	  kpSegments(kp,
	    chr = label_data$chr,
	    x0 = label_data$midpoint,
	    x1 = label_data$midpoint,
	    y0 = y_center,
	    y1 = y_center + 0.5 * del_y / max_freq / 4 / 0.25 * 0.22,
	    col = del_colors
	  )

	  kpAbline(kp, h = y_center + 0.5 * 0.15 / max_freq / 4 / 0.25 * 0.22, lty = 2, col = "black")

	  # Add track name on the left (increased cex to 1.6)
	  kpAddLabels(kp, labels = paste0(sub, '\n', 'n = ', patient_num[i]), 
	              r0 = r0 + 0.01, r1 = r1, pos = 1, srt = 90, 
	              label.margin = 0.02, cex = 1.6)
	  
	  # Axis tick marks and numbers on the right (added cex = 1.2)
	  kpAxis(kp,
	    side = "right",
	    numticks = 5,
	    r0 = r0,
	    r1 = r1,
	    labels = c(max_freq, max_freq/2, 0, max_freq/2, max_freq),
	    cex = 1.2
	  )
	}

	# ---- Add Unified Y-Axis Label ----
	# Increased cex to 1.8 and slightly adjusted margin to prevent overlap
	kpAddLabels(kp, side = "right", labels = "Frequency", srt = 90, pos = 1, 
	            label.margin = 0.06, cex = 1.8)

	# ---- Global Legend ----
	# Increased cex to 1.8
	legend(0.25, 0.15, inset = -0.02, xpd = TRUE,
	       legend = c("Amp (sig)", "Amp", "Del (sig)", "Del"),
	       col = c("darkred", "red", "black", "blue"),
	       lty = 1, lwd = 2, horiz = TRUE, bty = "n", cex = 1.8)

	dev.off()
}

if(TRUE)
{
  # Load necessary libraries
  library(ggplot2)
  library(ggrepel) # For better label placement

  # Read the data generated by Python
  data <- read.csv("../data/R_data/gene_data_for_r_1707.txt", sep = "\t", row.names = 1)
  data <- data[data[,'annotation'] != 'None', ]

  data$gene_symbol <- rownames(data)
  print(head(data))

  # Ensure Finalist is treated as a factor for mapping
  data$is_finalist <- factor(data$Finalist)

  # Create the ggplot
  p <- ggplot(data, aes(y = mean, x = avg_log2FoldChange, color = annotation)) +
    geom_point(aes(alpha = is_finalist, size = is_finalist)) +
    scale_alpha_manual(values = c("0" = 0.2, "1" = 1.0), guide = "none") +
    scale_size_manual(values = c("0" = 5, "1" = 10), guide = "none") +
    scale_x_continuous(limits = c(-5, 7)) +

    # Label gene names only for Finalist == 1 (increased size to 14)
    geom_text_repel(
  aes(label = ifelse(Finalist == 1, as.character(gene_symbol), "")),
  show.legend = FALSE,
  color = "black",
  size = 14,
  max.overlaps = Inf,        # Forces ggrepel to plot all points, ignoring overlaps
  max.iter = 10000,          # Gives algorithm more iterations to find space
  box.padding = 0.6,         # Adjusts space around text boxes
  point.padding = 0.3,       # Distance from the data point
  min.segment.length = 0     # Always draw leader lines to points when shifted
)+
    # Aesthetic improvements
    labs(
      title = "Gene Expression vs Log Fold Change",
      y = "Mean Expression",
      x = "Average Log2 Fold Change",
      color = "Subtype Annotation"
    ) +
    guides(color = guide_legend(override.aes = list(size = 8))) +

    # Base theme increased to base_size = 42 for large canvas (25x17)
    theme_classic(base_size = 42) +
    theme(
      plot.title = element_text(size = rel(1.4), face = "bold", hjust = 0.5, margin = margin(b = 20)),
      axis.title = element_text(size = rel(1.15), face = "bold"),
      axis.text  = element_text(size = rel(1.0), color = "black"),
      legend.title = element_text(size = rel(1.1), face = "bold"),
      legend.text  = element_text(size = rel(1.0)),
      legend.position = c(0.2, 0.9),
      legend.background = element_rect(fill = "transparent")
    )

  # Display the plot
  pdf("../results/Fig_2_A_exp_avg_log_latest_fisher.pdf", onefile = TRUE, width = 25, height = 17)
  print(p)
  dev.off()
}

if(TRUE)
{
	if (!requireNamespace("BiocManager", quietly = TRUE))
	    install.packages("BiocManager")

	BiocManager::install("biomaRt", force = TRUE)
	# Load libraries
	library(karyoploteR)
	library(GenomicRanges)
	library(biomaRt)

	############################################################
	# Step 1: Define your genes of interest
	############################################################

	fc_mat <- read.csv('../data/R_data/adc_target_log2.csv', sep=',', row.names = 1)
	gene_list <- rownames(fc_mat)
	gene_list <- c(gene_list, 'PVRL4')
	if(FALSE)
	{
		gene_list <- c(
			'NECTIN4', 'MUC1', 'MAL2', 'IGSF9', 'ERBB2', 'SUSD4',
			'ANO1', 'EFNA4', 'KCNK1', 'VANGL2', 'FZD6', 'TMEM97', 'EFNA1'
		)
	}

	# Expanded canvas dimensions to provide spacing for larger text
	pdf("../results/Fig_2_B_gene_locations_chr1_8_17_hg19.pdf", width = 12, height = 7)

	############################################################
	# Step 2: Retrieve coordinates from Ensembl (hg38)
	############################################################

	mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", GRCh = 37)

	gene_coords <- getBM(
	  attributes = c("hgnc_symbol", "chromosome_name", "start_position", "end_position"),
	  filters = "hgnc_symbol",
	  values = gene_list,
	  mart = mart
	)

	# Keep only standard chromosomes (1–22, X, Y)
	gene_coords <- subset(gene_coords, chromosome_name %in% c(1:22, "X", "Y"))

	cat("Detected genes and their chromosome locations (hg38):\n")
	print(gene_coords)

	############################################################
	# Step 3: Convert to GRanges
	############################################################

	gene_gr <- GRanges(
	  seqnames = paste0("chr", gene_coords$chromosome_name),
	  ranges = IRanges(
	    start = gene_coords$start_position,
	    end = gene_coords$end_position
	  ),
	  gene = gene_coords$hgnc_symbol
	)

	############################################################
	# Step 4: Determine which chromosomes to plot
	############################################################

	chrom_order <- paste0("chr", c(1:22, "X", "Y"))
	chroms_to_plot <- intersect(chrom_order, unique(seqnames(gene_gr)))

	cat("Chromosomes to plot (sorted):", paste(chroms_to_plot, collapse = ", "), "\n")

	############################################################
	# Step 5: Plot with karyoploteR (hg38)
	############################################################

	# Suppressed default labels via labels.plotter = NULL to apply custom larger font
	kp <- plotKaryotype(
	  genome = "hg38",
	  chromosomes = chroms_to_plot,
	  plot.type = 2,
	  labels.plotter = NULL,
	  cex = 1.5
	)

	# Enlarged chromosome names on the karyotype axis
	kpAddChromosomeNames(kp, cex = 1.3, srt = 0)

	# Plot gene markers with increased label text size (cex = 1.3)
	kpPlotMarkers(
	  kp,
	  data = gene_gr,
	  labels = gene_gr$gene,
	  adjust.label.position = TRUE,
	  label.margin = 0.01,
	  cex = 1.3,                       # Increased from 0.7
	  r0 = 0, r1 = 0.9,
	  label.col = "darkred",
	  line.color = "gray30",
	  lwd = 1.5                        # Thicker pointer line to match larger text
	)

	dev.off()
}

if(TRUE)
{
# complex heatmap to show log2 change
  library(ComplexHeatmap)
  library(circlize)
  library(grid)

  set.seed(123)

  ### 1. Load data
  fc_mat <- read.csv('../data/R_data/adc_target_log2.csv', sep = ',', row.names = 1)
  fdr_mat <- read.csv('../data/R_data/adc_target_p.csv', sep = ',', row.names = 1)

  # Significance matrix (TRUE if FDR < 0.0001)
  sig_mat <- fdr_mat < 0.0001

  ### 2. Color scale for fold change
  col_fun <- colorRamp2(
    c(-5, 0, 5),
    c("blue", "white", "red")
  )

  ### 3. Create a heatmap annotation layer for significance
  # Increased star size (fontsize = 28) for 25x17 canvas
  sig_anno <- function(j, i, x, y, width, height, fill) {
    if (sig_mat[i, j]) {
      grid.text("*", x = x, y = y, gp = gpar(fontsize = 28, col = "black"))
    }
  }

  ### 4. Build the heatmap with enlarged fonts
  ht <- Heatmap(
    as.matrix(fc_mat),
    name = "Fold Change",
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = TRUE,
    cell_fun = sig_anno,
    
    # Row and Column Titles
    row_title = "Genes",
    row_title_gp = gpar(fontsize = 32, fontface = "bold"),
    column_title = "Tissues",
    column_title_gp = gpar(fontsize = 32, fontface = "bold"),
    
    # Row and Column Labels (Gene & Tissue names)
    row_names_gp = gpar(fontsize = 22),
    column_names_gp = gpar(fontsize = 22),
    column_names_rot = 45,
    
    # Legend formatting
    heatmap_legend_param = list(
      title = "Fold Change",
      title_gp = gpar(fontsize = 26, fontface = "bold"),
      labels_gp = gpar(fontsize = 22),
      legend_height = unit(8, "cm"),
      grid_width = unit(1.2, "cm")
    )
  )

  ### 5. Draw heatmap
  pdf("../results/Fig_2_C_normal_tissue_fold_change.pdf", onefile = TRUE, width = 25, height = 17)
  draw(ht, padding = unit(c(10, 10, 10, 10), "mm"))
  dev.off()
}
