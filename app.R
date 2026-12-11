#
# This is a shiny application for running bulk RNAseq and associated downstream
# analyses (GO, GSEA, GAGE). Includes essential QC such as PCA, hierarchical
# clustering/heatmaps, library size plots and count density plots. Also included
# is the ability to explore specific gene sets (boxplots, volcanos etc), and
# compare different contrasts. Differential gene expression handled using 
# DESeq2.

required_packages <- c("limma",
                       
                       "edgeR",
                       
                       "Glimma",
                       
                       "org.Dm.eg.db",
                       
                       "org.Mm.eg.db",
                       
                       "org.Rn.eg.db",
                       
                       "org.Hs.eg.db",
                       
                       "org.Dr.eg.db",
                       
                       "gplots",
                       
                       "NMF",
                       
                       "BiasedUrn",
                       
                       "GO.db",
                       
                       "qusage",
                       
                       "Rsamtools",
                       
                       "Rsubread",
                       
                       "GenomicFeatures",
                       
                       "Rfastp",
                       
                       "biomaRt",
                       
                       "DESeq2",
                       
                       "IHW",
                       
                       "topGO",
                       
                       "apeglm",
                       
                       "clusterProfiler",
                       
                       "ashr",
                       
                       "goseq",
                       
                       "KEGGREST",
                       
                       "msigdbr",
                       
                       "GSEABase",
                       
                       "enrichplot",
                       
                       "gage",
                       
                       "gageData",
                       
                       "pathview",
                       
                       "sva",
                       
                       "RUVSeq",
                       
                       "vsn",
                       
                       "DBI",
                       
                       "tidyverse",
                       
                       "readxl",
                       
                       "multcomp",
                       
                       "ggthemes",
                       
                       "ggpubr",
                       
                       "ggsignif",
                       
                       "ggrepel",
                       
                       "lsmeans",
                       
                       "rstatix",
                       
                       "ggtext",
                       
                       "RColorBrewer",
                       
                       "ggsci",
                       
                       "ggprism",
                       
                       "patchwork",
                       
                       "minpack.lm",
                       
                       "rtracklayer",
                       
                       "sortable",
                       
                       "markdown",
                       
                       "treemap",
                       
                       "VennDiagram",
                       
                       "grid",
                       
                       "ggVennDiagram",
                       
                       "eulerr",
                       
                       "pheatmap",
                       
                       "plotly",
                       
                       "htmlwidgets",
                       
                       "shiny",
                       
                       "shinyFiles",
                       
                       "DT",
                       
                       "tidyr",
                       
                       "viridisLite")



# Install BiocManager if needed

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  
  install.packages("BiocManager")
  
}


# Try BiocManager first, then fallback to install.packages

for (pkg in required_packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    
    message("Trying BiocManager::install('", pkg, "')")
    
    tryCatch({
      
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
      
    }, error = function(e_bioc) {
      
      message("BiocManager failed. Trying install.packages('", pkg, "')")
      
      tryCatch({
        
        install.packages(pkg, dependencies = TRUE)
        
      }, error = function(e_cran) {
        
        message("Failed to install '", pkg, "' via both methods.")
        
      })
      
    })
    
  }
  
}


# Packages loading


invisible(lapply(required_packages, library, character.only = TRUE))



# Increase upload size 

options(shiny.maxRequestSize = 1024 * 1024^2)  # 1 GB (uncompressed GTFs can be large)

# Set seed for anything which requires random number generation (for reproducibility)

set.seed(123)

#### UI ####

ui <- fluidPage(
  titlePanel("RNA-seq Analysis"),
  #### ---- Sidebar panel UI ---- ####
  sidebarLayout(
    sidebarPanel(width = 3,
                 selectInput("organism", "Select organism:",
                             choices = c(
                               "Rat (Rattus norvegicus)" = "org.Rn.eg.db",
                               "Mouse (Mus musculus)" = "org.Mm.eg.db",
                               "Human (Homo sapiens)" = "org.Hs.eg.db",
                               "Drosophila (Drosophila melanogaster)" = "org.Dm.eg.db",
                               "Zebrafish (Danio rerio)" = "org.Dr.eg.db"
                             ),
                             selected = "org.Dm.eg.db"
                 ),
                 fileInput("countsFile", "Upload Count Data (.rds, .csv, .tsv, .txt, .xls)",
                           accept = c(".rds", ".csv", ".tsv", ".txt", ".xls")),
                 conditionalPanel(
                   condition = "output.isPlainCountTable",
                   uiOutput("geneLengthStatusUI"),
                   fileInput("gtfFile",
                             "Upload GTF annotation (.gtf / .gtf.gz) — recommended",
                             accept = c(".gtf", ".gz")),
                   helpText("Computes union-exon gene lengths locally (the same definition featureCounts uses).",
                            "Use the GTF you counted against. Matches on gene_id or gene_name/gene_symbol,",
                            "whichever fits your count table."),
                   tags$div(
                     style = "margin-top: 10px; padding-top: 6px; border-top: 1px solid #ddd;",
                     h5("Other gene length sources"),
                     numericInput("ensemblRelease", "Ensembl archive release for biomaRt:",
                                  value = 115, min = 80, step = 1),
                     actionButton("fetchBiomartBtn", HTML("Fetch gene lengths from Ensembl (biomaRt)<br><small>(check organism first)</small>"),
                                  icon = icon("download")),
                     helpText("Fetches median transcript lengths from an Ensembl archive site (requires internet).",
                              "BioMart is no longer served from the current Ensembl site, so an archive release is used;",
                              "archives are eventually retired, so prefer the GTF option."),
                     fileInput("geneLengthFile",
                               "Upload Gene Lengths (.csv/.tsv/.txt — two columns: GeneID, Length)",
                               accept = c(".csv", ".tsv", ".txt"))
                   ),
                   helpText("Gene lengths enable length-bias correction in GO analysis.",
                            "Priority: uploaded length file > lengths in the count file > GTF > biomaRt.")
                 ),
                 radioButtons("sampleInfoMode", "Sample info source:",
                              choices = c("Upload file" = "upload", "Define groups manually" = "manual"),
                              selected = "upload", inline = TRUE),
                 conditionalPanel(
                   condition = "input.sampleInfoMode == 'upload'",
                   fileInput("sampleInfoFile", "Upload SampleInfo file", accept = c(".txt", ".tsv", ".csv", ".xlsx", ".xls"))
                 ),
                 conditionalPanel(
                   condition = "input.sampleInfoMode == 'manual'",
                   helpText("Groups are assigned to count columns in the order shown on the",
                            tags$b("Count Columns"), "tab. Drag columns there so each group's",
                            "replicates are adjacent, then add groups in that order."),
                   textInput("manualGroupName", "Group name:", placeholder = "e.g. Control"),
                   numericInput("manualGroupN", "Number of replicates (n):", value = 3, min = 1, step = 1),
                   actionButton("addGroupBtn", "Add group", icon = icon("plus")),
                   br(), br(),
                   # Long count-column names (e.g. CLN3MB1-head-1_S29_R1_clean) overflowed
                   # the sidebar: wrap anywhere, shrink text, and scroll as a last resort.
                   tags$style(HTML("
                     #manualGroupsTable table { width: 100%; table-layout: fixed; font-size: 0.85em; }
                     #manualGroupsTable th, #manualGroupsTable td {
                       overflow-wrap: anywhere; word-break: break-word; vertical-align: top;
                     }
                     #manualGroupsTable th:nth-child(2), #manualGroupsTable td:nth-child(2) { width: 2.5em; }
                   ")),
                   div(style = "overflow-x: auto; max-width: 100%;",
                       tableOutput("manualGroupsTable")),
                   fluidRow(
                     column(6, actionButton("clearGroupsBtn", "Clear all", icon = icon("trash"))),
                     column(6, actionButton("confirmGroupsBtn", "Confirm groups", icon = icon("check"),
                                            class = "btn-success"))
                   ),
                   br(),
                   uiOutput("manualSampleCountMsg")
                 ),
                 conditionalPanel(
                   condition = "output.inputsReady",
                   tags$hr(),
                   h5("Sample filter"),
                   helpText("Deselect samples to exclude them from all analyses."),
                   uiOutput("sampleFilterUI"),
                   tags$hr()
                 ),
                 numericInput("lfcThreshold", "log2 Fold Change threshold", value = 0.5, min = 0),
                 numericInput("padjThreshold", "Adjusted p-value threshold (FDR)", value = 0.05, min = 0, max = 1),
                 checkboxInput("filterlow", "Automatically filter low-expression genes?", value = TRUE),
                 radioButtons("deseqfilter", "P-value adjustment filtering:",
                              choices = c("DESeq2 independent filtering" = "default",
                                          "IHW (Independent Hypothesis Weighting)" = "ihw",
                                          "None (standard BH only)" = "none"),
                              selected = "default"),
                 checkboxInput("applyLfcShrink", "Apply LFC shrinkage?", value = FALSE),
                 conditionalPanel(
                   condition = "input.applyLfcShrink",
                   selectInput("shrinkMethod", "Shrinkage method:",
                               choices = c("ashr" = "ashr",
                                           "normal (legacy)" = "normal"),
                               selected = "ashr"),
                   helpText("Shrinkage stabilises LFC estimates for low-count genes.",
                            "Shrunken LFCs are used for ranking (GSEA) and visualisation.",
                            "P-values and significance calls are unaffected.",
                            tags$br(),
                            tags$b("ashr"), " — recommended; works with any contrast.",
                            tags$br(),
                            tags$b("normal"), " — the original DESeq2 method; less precise but preserves padj directly.")
                 ),
                 uiOutput("groupOrderUI"),
                 uiOutput("contrastSelectUI"),
                 uiOutput("convertToSymbolUI"),
                 checkboxInput("filterLncRNA", "Filter out lncRNAs (keep only protein-coding)", value = FALSE),
                 actionButton("analyzeBtn", "Run Analysis"),
                 conditionalPanel(
                   condition = "output.inputsReady",
                   checkboxInput("viewPreview", "Preview input files", value = TRUE)
                 )
                 
    ),
    #### ---- Main Panel UI ---- ####
    mainPanel(
      conditionalPanel(
        condition = "output.hasCounts",
        tabsetPanel(
          id = "mainTabs",
          tabPanel("Count Columns", value = "countCols",
                   fluidRow(
                     column(12,
                            h4("Count table columns"),
                            p("Columns as they appear in the uploaded count data (for featureCounts RDS files,",
                              "these are the BAM file names). Drag columns to reorder them.",
                              "Manually defined groups are assigned to columns in this order;",
                              "an uploaded sample info file is matched by name (SampleName or FileName),",
                              "so its ordering is unaffected unless no names match."))
                   ),
                   fluidRow(
                     column(5,
                            actionButton("colOrderAlpha", "Sort A\u2013Z", icon = icon("sort-alpha-down")),
                            actionButton("colOrderReset", "Reset to file order", icon = icon("undo")),
                            br(), br(),
                            uiOutput("countColOrderUI")
                     ),
                     column(7,
                            h5("Column summary (current order)"),
                            DT::dataTableOutput("countColSummary"),
                            h5("First rows of the count table (current order)"),
                            DT::dataTableOutput("countColPreview")
                     )
                   )
          ),
          tabPanel("Input Preview", 
                   tableOutput("previewTable"),
                   h4("Log"),
                   verbatimTextOutput("log", ),
                   actionButton("clearlogbtn", "Clear log")),
          tabPanel("Sample Info", tableOutput("sampleInfo")),
          tabPanel("PCA",
                   fluidRow(
                     column(2, selectInput("pcaXaxis", "X axis:", choices = paste0("PC", 1:10), selected = "PC1")),
                     column(2, selectInput("pcaYaxis", "Y axis:", choices = paste0("PC", 1:10), selected = "PC2"))
                   ),
                   fluidRow(
                     column(2,
                            sliderInput("pointsize", "Point size", min = 0, max = 20, step = 0.5, 
                                        value = 10)
                     ),
                     column(2,
                            sliderInput("labelsize", "Label font size", min = 0, max = 20, step = 0.5, 
                                        value = 10)
                     ),
                     column(2,
                            sliderInput("legendtitlesize", "Legend title size", min = 0, max = 20, step = 0.5, 
                                        value = 10)
                     ),
                     column(2,
                            sliderInput("axistitlesize", "Axis title size", min = 0, max = 30, step = 0.5, 
                                        value = 14)
                     ),
                     column(2,
                            sliderInput("axistextsize", "Axis text size", min = 0, max = 20, step = 0.5, 
                                        value = 10),
                     ),
                     column(2,
                            sliderInput("legendtextsize", "Legend text size", min = 0, max = 20, step = 0.5, 
                                        value = 10),
                     )),
                   fluidRow(
                     plotOutput("pcaPlot")
                   ),
                   fluidRow(
                     column(12,
                            h4("Scree / Elbow Plot"),
                            plotOutput("elbowPlot", height = "300px")
                     )
                   ),
                   fluidRow(
                     column(3, selectInput("pcChoice", "Show loadings for:",
                                           choices = paste0("PC", 1:5), selected = "PC1")),
                     column(3, numericInput("pcTopN", "Top N genes per end:", value = 15, min = 5, max = 50))
                   ),
                   plotOutput("pcLoadingPlot", height = "450px"),
                   DT::dataTableOutput("pcLoadingTable"),
                   downloadButton("dl_pc_loadings", "Download loadings"),
                   conditionalPanel(
                     condition = "output.analysisReady",
                     downloadButton("dl_vsd", "Download vst-normalised count matrix")
                   )),
          tabPanel("Other QC",
                   fluidRow(
                     h3("Library sizes"),
                     plotOutput("libSizePlot"),
                     h3("Unfiltered counts"),
                     plotOutput("density_unfiltered"),
                     h3("Filtered counts (if filtering selected)"),
                     plotOutput("density_filtered"),
                     h3("Distribution of unadjusted P-values"),
                     plotOutput("pvalueplot"),
                     h3("Distribution of adjusted P-values"),
                     plotOutput("padjplot"),
                   )),
          tabPanel("DE Results", dataTableOutput("deTable"),
                   conditionalPanel(
                     condition = "output.analysisReady",
                     downloadButton("dl_res", "Download DE table")
                   )
          ),
          tabPanel("Heatmap",
                   fluidRow(
                     column(3,
                            radioButtons("heatmapGeneSource", "Gene selection:",
                                         choices = c("Top DE genes" = "de",
                                                     "Most variable genes (all samples)" = "variance"),
                                         selected = "de")
                     ),
                     column(3,
                            numericInput("heatmapTopN", "Number of genes", 
                                         value = 50, min = 10, max = 500, step = 10)
                     ),
                     column(3,
                            conditionalPanel(
                              condition = "input.heatmapGeneSource == 'de'",
                              selectInput("heatmapSortBy", "Sort genes by:",
                                          choices = c("Adjusted p-value" = "padj", 
                                                      "log2 Fold Change (absolute)" = "abs_lfc",
                                                      "Test statistic (absolute)" = "abs_stat"),
                                          selected = "padj")
                            )
                     ),
                     column(3,
                            selectInput("heatmapScale", "Scale data:",
                                        choices = c("Row (gene)" = "row",
                                                    "Column (sample)" = "column", 
                                                    "None" = "none"),
                                        selected = "row")
                     )
                   ),
                   fluidRow(
                     column(3,
                            checkboxInput("heatmapClusterRows", "Cluster rows (genes)", value = TRUE)
                     ),
                     column(3,
                            checkboxInput("heatmapClusterCols", "Cluster columns (samples)", value = TRUE)
                     ),
                     column(3,
                            selectInput("heatmapColorScheme", "Color scheme:",
                                        choices = c("Blue-White-Red" = "RdBu",
                                                    "Red-White-Blue" = "RdYlBu", 
                                                    "Viridis" = "viridis",
                                                    "Plasma" = "plasma"),
                                        selected = "RdBu")
                     ),
                     column(3,
                            checkboxInput("heatmapShowRowNames", "Show gene names", value = TRUE)
                     ),
                     column(3,
                            checkboxInput("heatmapShowColNames", "Show sample names", value = TRUE)
                     )
                   ),
                   fluidRow(
                     column(6,
                            selectInput("heatmapGroups", "Groups to include:",
                                        choices = NULL,
                                        selected = NULL,
                                        multiple = TRUE)
                     )
                   ),
                   plotOutput("heatmapPlot", height = "600px")
          ),
          tabPanel("GO",
                   fluidRow(
                     column(4,
                            actionButton("runGO", "Run GO"),
                            selectInput("GOontology", "Ontology", c("BP","MF","CC"), selected = "BP"),
                            numericInput("GOnumber", "No. of categories to show", value = 10, min = 1, step = 1),
                            selectInput("GOdirection", "Direction",
                                        choices = c("Both (combined)" = "both",
                                                    "Upregulated only" = "up",
                                                    "Downregulated only" = "down",
                                                    "Split (Up vs Down)" = "split"),
                                        selected = "both")
                     ),
                     column(8,
                            uiOutput("GOBarplotUI"),
                            DT::dataTableOutput("goTable"),
                            downloadButton("dl_go", "Download GO table")
                     )
                   )
          ),
          tabPanel("GSEA",
                   fluidRow(
                     column(4, 
                            selectInput("gsea_type", "Pathways to analyse:",
                                        choices = c(
                                          "GO",
                                          "Wiki Pathways",
                                          "KEGG"
                                        ),
                                        selected = "GO"
                            ),
                            conditionalPanel(
                              condition = "input.gsea_type == 'Wiki Pathways'",
                              selectInput("wikiorg", "Select Wiki Pathways Organism",
                                          choices = c("Homo sapiens", 
                                                      "Mus musculus",
                                                      "Drosophila melanogaster",
                                                      "Rattus norvegicus",
                                                      "Danio rerio"),
                                          selected = "Drosophila melanogaster")
                            ),
                            conditionalPanel(
                              condition = "input.gsea_type == 'KEGG'",
                              selectInput("keggorg", "Select KEGG Organism",
                                          choices = c(
                                            "Human (Homo sapiens)" = "hsa",
                                            "Mouse (Mus musculus)" = "mmu",
                                            "Rat (Rattus norvegicus)" = "rno",
                                            "Drosophila (Drosophila melanogaster)" = "dme",
                                            "Zebrafish (Danio rerio)" = "dre"
                                          ),
                                          selected = "dme")
                            ),
                            conditionalPanel(
                              condition = "input.gsea_type == 'GO'",
                              selectInput("gseaOnt", "Ontology", c("BP","MF","CC"), selected = "BP")
                            ),
                            selectInput("gseaMetric", "Rank by", 
                                        c("stat", "log2FoldChange", "Shrunken log2FC" = "shrunkLFC"), 
                                        selected = "stat"),
                            numericInput("gseaP", "p-value cutoff", value = 0.05, min = 0, max = 1, step = 0.01),
                            numericInput("gseaMin", "Min gene set size", value = 10, min = 5, step = 5),
                            numericInput("gseaMax", "Max gene set size", value = 500, min = 50, step = 50),
                            numericInput("numcategories", "No. of categories to show", value = 10, min = 1, step = 1),
                            actionButton("runGSEA", "Run GSEA"),
                     ),
                     column(8,
                            plotOutput("gseaDotplot"),
                            selectizeInput("gseaTerm", "Show enrichment plot for:", choices = NULL, multiple = FALSE),
                            plotOutput("gseaEnrichPlot"),
                            DT::dataTableOutput("gseaTable"),
                            downloadButton("dl_gsea", "Download GSEA table")
                     )
                   )
                   
          ),
          tabPanel("GAGE (KEGG)",
                   fluidRow(
                     column(4,
                            actionButton("runGAGE", "Run GAGE (KEGG)"),
                            numericInput("gageP", "q-value cutoff", value = 0.1, min = 0, max = 1, step = 0.01),
                            numericInput("gageMin", "Min geneset size", value = 10, min = 2, max = 1000, step = 1),
                            numericInput("gageMax", "Max geneset size", value = 1000, min = 2, max = 5000, step = 10),
                            selectInput("gageMetric", "Use metric",
                                        choices = c("log2FoldChange", "stat", 
                                                    "Shrunken log2FC" = "shrunkLFC"), 
                                        selected = "stat"),
                            checkboxInput("gageSameDir", "Same direction (one-sided)", value = TRUE)
                     ),
                     column(8,
                            h4("Significant pathways (Upregulated)"),
                            DT::dataTableOutput("gageUpTable"),
                            downloadButton("dl_gage_up", "Download GAGE up table"),
                            h4("Significant pathways (Downregulated)"),
                            DT::dataTableOutput("gageDownTable"),
                            downloadButton("dl_gage_down", "Download GAGE down table")
                     )
                   ),
                   hr(),
                   fluidRow(
                     column(4,
                            selectInput("keggPathway", "Pathway to render (KEGG ID):", choices = NULL),
                            downloadButton("dl_pathview", "Download pathway PNG")
                     ),
                     column(8,
                            imageOutput("keggPathview", height = "600px")
                     )
                   )
          ),
          tabPanel("Standard volcano plot",
                   column(3,
                          sliderInput("topgenes", "How many top genes to label?",min = 1, max = 100, step = 1, 
                                      value = 50),
                   ),
                   column(3,
                          sliderInput("volcpointsize", "Point size", min = 0, max = 20, step = 0.5, 
                                      value = 2)
                   ),
                   column(3,
                          sliderInput("volclabelsize", "Label font size", min = 0, max = 20, step = 0.5, 
                                      value = 3)
                   ),
                   column(3,
                          sliderInput("volclegendtitlesize", "Legend title size", min = 0, max = 20, step = 0.5, 
                                      value = 14)
                   ),
                   column(3,
                          sliderInput("volclegendtextsize", "Legend text size", min = 0, max = 20, step = 0.5, 
                                      value = 12)
                   ),
                   column(3,
                          sliderInput("volcaxistitlesize", "Axis title size", min = 0, max = 30, step = 0.5, 
                                      value = 16)
                   ),
                   column(3,
                          sliderInput("volcaxistextsize", "Axis text size", min = 0, max = 20, step = 0.5, 
                                      value = 12)
                   ),
                   column(3,
                          selectInput("volcYaxis", "Y-axis metric:",
                                      choices = c("Adjusted p-value" = "padj",
                                                  "P-value" = "pvalue",
                                                  "s-value (requires ashr shrinkage)" = "svalue"),
                                      selected = "padj")
                   ),
                   column(3,
                          checkboxInput("volcUseShrunk", "Use shrunken log2FC on x-axis?", value = FALSE)
                   ),
                   plotOutput("standardvolcanoplot",
                              width = "90%", height = "500px")
                   
          ),
          tabPanel("Interactive Volcano Plot",
                   fluidRow(
                     column(4,
                            selectInput("iVolcYaxis", "Y-axis metric:",
                                        choices = c("Adjusted p-value" = "padj",
                                                    "s-value (requires ashr shrinkage)" = "svalue"),
                                        selected = "padj")
                     )
                   ),
                   plotlyOutput("volcanoPlot"),
                   plotOutput("geneBoxplot")),
          
          # ---- Explore Gene Sets Tab ----
          tabPanel("Explore Gene Sets",
                   fluidRow(
                     column(12,
                            h4("Explore Genes in a GO / GSEA / KEGG Term"),
                            p("Select a term from a completed analysis, then view its genes as a heatmap, boxplots, or highlighted on a volcano plot.")
                     )
                   ),
                   hr(),
                   fluidRow(
                     column(4,
                            selectInput("exploreSource", "Source analysis:",
                                        choices = c("GO" = "go", "GSEA" = "gsea", "KEGG (GAGE)" = "kegg")),
                            uiOutput("exploreTermUI"),
                            actionButton("loadTermGenesBtn", "Load genes for this term",
                                         icon = icon("search")),
                            br(), br(),
                            uiOutput("exploreGeneCountMsg"),
                            hr(),
                            h5("Heatmap options"),
                            selectInput("exploreHeatScale", "Scale:",
                                        choices = c("Row (gene)" = "row", "Column (sample)" = "column", "None" = "none"),
                                        selected = "row"),
                            selectInput("exploreHeatColor", "Color scheme:",
                                        choices = c("Blue-White-Red" = "RdBu", "Viridis" = "viridis"),
                                        selected = "RdBu"),
                            selectInput("exploreHeatmapGroups", "Groups to include:",
                                        choices = NULL, selected = NULL, multiple = TRUE),
                            hr(),
                            h5("Volcano options"),
                            sliderInput("exploreVolcLabelSize", "Label size", 1, 8, 3, step = 0.5),
                            sliderInput("exploreVolcPtSize", "Point size", 0.5, 6, 2, step = 0.5),
                            sliderInput("exploreVolcAlpha", "Background point opacity", 0.01, 1, 0.1, step = 0.01),
                            checkboxInput("exploreVolcUseShrunk", "Use shrunken log2FC on x-axis?", value = FALSE),
                            selectInput("exploreVolcYaxis", "Y-axis metric:",
                                        choices = c("Adjusted p-value" = "padj",
                                                    "s-value (requires ashr shrinkage)" = "svalue"),
                                        selected = "padj")
                     ),
                     column(8,
                            tabsetPanel(id = "exploreSubTabs",
                                        tabPanel("Gene Table",
                                                 DT::dataTableOutput("exploreGeneTable"),
                                                 downloadButton("dl_explore_genes", "Download gene list")
                                        ),
                                        tabPanel("Heatmap",
                                                 plotOutput("exploreHeatmap", height = "550px")
                                        ),
                                        tabPanel("Boxplots",
                                                 uiOutput("exploreBoxplotGeneUI"),
                                                 plotOutput("exploreBoxplot", height = "400px")
                                        ),
                                        tabPanel("Volcano",
                                                 plotOutput("exploreVolcano", height = "500px")
                                        )
                            )
                     )
                   )
          ),
          
          # ---- Boxplot Tab ----
          tabPanel("Boxplot",
                   fluidRow(
                     column(12,
                            h4("Gene Expression Boxplot"),
                            p("Select a gene to view its VST-normalised expression across groups.")
                     )
                   ),
                   hr(),
                   fluidRow(
                     # --- Controls column ---
                     column(3,
                            selectizeInput("bpGene", "Select gene:", choices = NULL,
                                           options = list(placeholder = "Type to search...")),
                            selectInput("bpGroups", "Groups to include:",
                                        choices = NULL, selected = NULL, multiple = TRUE),
                            hr(),
                            h5("Aesthetics"),
                            selectInput("bpPalette", "Colour palette:",
                                        choices = c("Set2" = "Set2",
                                                    "Paired" = "Paired",
                                                    "Dark2" = "Dark2",
                                                    "Pastel1" = "Pastel1",
                                                    "Set1" = "Set1",
                                                    "Set3" = "Set3",
                                                    "npg (Nature)" = "npg",
                                                    "aaas (Science)" = "aaas",
                                                    "lancet" = "lancet",
                                                    "jco (JCO)" = "jco",
                                                    "d3" = "d3",
                                                    "viridis" = "viridis"),
                                        selected = "Set2"),
                            sliderInput("bpFillAlpha", "Box fill opacity",
                                        min = 0, max = 1, value = 0.5, step = 0.05),
                            sliderInput("bpPointSize", "Point size",
                                        min = 0.5, max = 8, value = 2, step = 0.5),
                            sliderInput("bpPointAlpha", "Point opacity",
                                        min = 0, max = 1, value = 0.6, step = 0.05),
                            sliderInput("bpJitterWidth", "Jitter width",
                                        min = 0, max = 0.5, value = 0.2, step = 0.05),
                            sliderInput("bpLineWidth", "Box line thickness",
                                        min = 0.1, max = 3, value = 0.6, step = 0.1),
                            sliderInput("bpOutlierSize", "Outlier point size (0 = hide)",
                                        min = 0, max = 5, value = 0, step = 0.5),
                            hr(),
                            h5("Text & axes"),
                            sliderInput("bpTitleSize", "Title font size",
                                        min = 8, max = 30, value = 16, step = 1),
                            sliderInput("bpAxisTitleSize", "Axis title size",
                                        min = 8, max = 24, value = 14, step = 1),
                            sliderInput("bpAxisTextSize", "Axis text size",
                                        min = 6, max = 20, value = 12, step = 1),
                            sliderInput("bpLegendTextSize", "Legend text size",
                                        min = 6, max = 20, value = 11, step = 1),
                            numericInput("bpYmin", "Y-axis min (leave blank for auto)",
                                         value = NA),
                            numericInput("bpYmax", "Y-axis max (leave blank for auto)",
                                         value = NA),
                            hr(),
                            h5("Plot dimensions"),
                            sliderInput("bpWidth", "Plot width (px)",
                                        min = 200, max = 1600, value = 500, step = 50),
                            sliderInput("bpHeight", "Plot height (px)",
                                        min = 200, max = 1200, value = 500, step = 50),
                            numericInput("bpDPI", "Download DPI", value = 300, min = 72, max = 600, step = 50),
                            downloadButton("dl_boxplot", "Download PNG")
                     ),
                     # --- Plot column ---
                     column(9,
                            uiOutput("bpPlotUI")
                     )
                   )
          ),
          
          # ---- Compare Contrasts Tab ----
          tabPanel("Compare Contrasts",
                   fluidRow(
                     column(12,
                            h4("Compare DEGs Across Multiple Contrasts"),
                            p("Run additional contrasts from the same DESeq2 dataset and compare their DEGs via Venn/Euler diagrams, 
                   volcano plots, and downstream analyses (GO, GSEA, GAGE/pathview) on shared or unique gene sets.")
                     )
                   ),
                   hr(),
                   
                   # --- Contrast builder ---
                   fluidRow(
                     column(3,
                            h5("Add a contrast to compare"),
                            uiOutput("cmpNumeratorUI"),
                            uiOutput("cmpDenominatorUI"),
                            numericInput("cmpLFC", "LFC threshold", value = 0.5, min = 0),
                            numericInput("cmpPadj", "Adj. p-value threshold", value = 0.05, min = 0, max = 1, step = 0.01),
                            actionButton("addContrastBtn", "Add Contrast", icon = icon("plus")),
                            br(), br(),
                            actionButton("clearContrastsBtn", "Clear All Contrasts", icon = icon("trash"))
                     ),
                     column(9,
                            h5("Contrasts queued (including primary contrast from sidebar):"),
                            tableOutput("contrastListTable")
                     )
                   ),
                   hr(),
                   
                   # --- Venn / Euler ---
                   fluidRow(
                     column(12, h4("Venn / Euler Diagram"))
                   ),
                   fluidRow(
                     column(3,
                            selectInput("vennType", "Diagram type", 
                                        choices = c("Venn (ggVennDiagram)" = "venn",
                                                    "Euler (eulerr)" = "euler"),
                                        selected = "venn"),
                            selectInput("vennDEGdirection", "DEG direction",
                                        choices = c("Both (|LFC| threshold)" = "both",
                                                    "Upregulated only" = "up",
                                                    "Downregulated only" = "down"),
                                        selected = "both"),
                            actionButton("runVennBtn", "Find DEGs and Draw Diagram", icon = icon("circle")),
                            br(), br(),
                            downloadButton("dl_venn", "Download PNG")
                     ),
                     column(9,
                            plotOutput("vennPlot")
                     )
                   ),
                   hr(),
                   
                   # --- Interaction / Custom Contrast ---
                   fluidRow(
                     column(12,
                            h4("Interaction & Custom Contrasts"),
                            p("Test interactions or build any arbitrary contrast from your group levels.",
                              tags$br(),
                              tags$b("Pairwise interaction:"), " tests whether one effect differs from another (difference of differences).",
                              tags$br(),
                              tags$b("Custom contrast:"), " assign numeric weights to each group level for any linear contrast.",
                              " Weights must sum to zero. For example, an epistasis/non-additivity test for",
                              " RNAi_A, RNAi_B, RNAi_AB, and Control would use weights: AB = +1, A = \u22121, B = \u22121, Control = +1."))
                   ),
                   fluidRow(
                     column(3,
                            radioButtons("ixnMode", "Contrast mode:",
                                         choices = c("Pairwise interaction (2 effects)" = "pairwise",
                                                     "Custom contrast (any weights)" = "custom"),
                                         selected = "pairwise"),
                            
                            # --- Pairwise mode controls ---
                            conditionalPanel(
                              condition = "input.ixnMode == 'pairwise'",
                              wellPanel(
                                h5("Effect 1"),
                                helpText("e.g. the effect of food in genotype A"),
                                uiOutput("ixnNum1UI"),
                                uiOutput("ixnDen1UI")
                              ),
                              wellPanel(
                                h5("Effect 2 (subtracted from Effect 1)"),
                                helpText("e.g. the effect of food in genotype B"),
                                uiOutput("ixnNum2UI"),
                                uiOutput("ixnDen2UI")
                              )
                            ),
                            
                            # --- Custom mode controls ---
                            conditionalPanel(
                              condition = "input.ixnMode == 'custom'",
                              wellPanel(
                                h5("Group weights"),
                                helpText("Assign a numeric weight to each group level.",
                                         "Weights must sum to zero for a valid contrast.",
                                         "Groups with weight 0 are excluded."),
                                uiOutput("ixnCustomWeightsUI"),
                                textOutput("ixnWeightSum")
                              ),
                              wellPanel(
                                h5("Reference group for individual LFCs"),
                                helpText("Each group's LFC will be shown relative to this group",
                                         "(e.g. select your control)."),
                                uiOutput("ixnRefGroupUI")
                              ),
                              wellPanel(
                                h5("Presets"),
                                helpText("Auto-fill weights for common designs:"),
                                uiOutput("ixnPresetUI"),
                                actionButton("ixnApplyPresetBtn", "Apply preset",
                                             icon = icon("magic"))
                              )
                            ),
                            
                            # --- Shared controls ---
                            numericInput("ixnPadj", "Adj. p-value threshold", value = 0.05,
                                         min = 0, max = 1, step = 0.01),
                            numericInput("ixnLFC", "LFC threshold",
                                         value = 0, min = 0, step = 0.1),
                            sliderInput("ixnVolcTop", "Top genes to label", 1, 80, 20, step = 1),
                            checkboxInput("ixnVolcUseShrunk", "Use shrunken log2FC on x-axis?", value = FALSE),
                            actionButton("runIxnBtn", "Run Contrast Test",
                                         icon = icon("not-equal")),
                            br(), br(),
                            downloadButton("dl_ixn", "Download results CSV")
                     ),
                     column(9,
                            wellPanel(
                              style = "background-color: #f8f9fa;",
                              textOutput("ixnFormula")
                            ),
                            plotOutput("ixnVolcano", height = "420px"),
                            br(),
                            conditionalPanel(
                              condition = "input.ixnMode == 'pairwise'",
                              plotOutput("ixnScatter", height = "460px"),
                              br()
                            ),
                            DT::dataTableOutput("ixnTable")
                     )
                   ),
                   hr(),
                   
                   # --- Gene tables from Venn regions ---
                   fluidRow(
                     column(12, h4("Explore Gene Sets from Venn Diagram"))
                   ),
                   fluidRow(
                     column(4,
                            uiOutput("vennSetSelectorUI"),
                            actionButton("loadVennGenesBtn", "Load genes for this set", icon = icon("table"))
                     ),
                     column(8,
                            DT::dataTableOutput("vennGenesTable"),
                            downloadButton("dl_venn_genes", "Download gene list")
                     )
                   ),
                   hr(),
                   
                   # --- Volcano plots coloured by Venn membership ---
                   fluidRow(
                     column(12, h4("Volcano Plots Coloured by Overlap"))
                   ),
                   fluidRow(
                     column(3,
                            uiOutput("vennVolcContrastUI"),
                            uiOutput("vennVolcContextUI"),
                            sliderInput("cmpVolcTop", "Top genes to label", 1, 80, 20, step = 1),
                            sliderInput("cmpVolcPtSz", "Point size", 0.5, 6, 2, step = 0.5),
                            checkboxInput("cmpVolcUseShrunk", "Use shrunken log2FC on x-axis?", value = FALSE),
                            selectInput("cmpVolcYaxis", "Y-axis metric:",
                                        choices = c("Adjusted p-value" = "padj",
                                                    "s-value (requires ashr shrinkage)" = "svalue"),
                                        selected = "padj"),
                            actionButton("runCmpVolcBtn", "Draw Volcano", icon = icon("chart-line"))
                     ),
                     column(9,
                            plotOutput("cmpVolcanoPlot", height = "450px")
                     )
                   ),
                   hr(),
                   
                   # --- Downstream analyses on a selected gene set ---
                   fluidRow(
                     column(12, h4("Downstream Analysis on Selected Gene Set"))
                   ),
                   fluidRow(
                     column(3,
                            uiOutput("dsSetSelectorUI"),
                            hr(),
                            h5("GO analysis"),
                            selectInput("cmpGOont", "Ontology", c("BP","MF","CC"), selected = "BP"),
                            numericInput("cmpGOnum", "Categories to show", value = 10, min = 1, step = 1),
                            selectInput("cmpGOdirection", "Direction",
                                        choices = c("Both (combined)" = "both",
                                                    "Upregulated only" = "up",
                                                    "Downregulated only" = "down",
                                                    "Split (Up vs Down)" = "split"),
                                        selected = "both"),
                            actionButton("runCmpGOBtn", "Run GO", icon = icon("dna")),
                            hr(),
                            h5("GSEA"),
                            selectInput("cmpGseaType", "Pathways to analyse:",
                                        choices = c("GO", "Wiki Pathways", "KEGG"),
                                        selected = "GO"),
                            conditionalPanel(
                              condition = "input.cmpGseaType == 'Wiki Pathways'",
                              selectInput("cmpWikiorg", "Select Wiki Pathways Organism",
                                          choices = c("Homo sapiens",
                                                      "Mus musculus",
                                                      "Drosophila melanogaster",
                                                      "Rattus norvegicus",
                                                      "Danio rerio"),
                                          selected = "Drosophila melanogaster")
                            ),
                            conditionalPanel(
                              condition = "input.cmpGseaType == 'KEGG'",
                              selectInput("cmpKeggorg", "Select KEGG Organism",
                                          choices = c(
                                            "Human (Homo sapiens)" = "hsa",
                                            "Mouse (Mus musculus)" = "mmu",
                                            "Rat (Rattus norvegicus)" = "rno",
                                            "Drosophila (Drosophila melanogaster)" = "dme",
                                            "Zebrafish (Danio rerio)" = "dre"
                                          ),
                                          selected = "dme")
                            ),
                            conditionalPanel(
                              condition = "input.cmpGseaType == 'GO'",
                              selectInput("cmpGseaOnt", "Ontology", c("BP","MF","CC"), selected = "BP")
                            ),
                            selectInput("cmpGseaMetric", "Rank by", 
                                        c("stat", "log2FoldChange", "Shrunken log2FC" = "shrunkLFC"), 
                                        selected = "stat"),
                            numericInput("cmpGseaP", "p-value cutoff", value = 0.05, min = 0, max = 1, step = 0.01),
                            numericInput("cmpGseaMin", "Min gene set size", value = 10, min = 5, step = 5),
                            numericInput("cmpGseaMax", "Max gene set size", value = 500, min = 50, step = 50),
                            numericInput("cmpGseaNum", "Categories to show", value = 10, min = 1, step = 1),
                            actionButton("runCmpGseaBtn", "Run GSEA", icon = icon("dna")),
                            hr(),
                            h5("GAGE / KEGG"),
                            numericInput("cmpGageP", "q-value cutoff", value = 0.1, min = 0, max = 1, step = 0.01),
                            numericInput("cmpGageMin", "Min geneset size", value = 10, min = 2, step = 1),
                            numericInput("cmpGageMax", "Max geneset size", value = 1000, min = 2, step = 10),
                            selectInput("cmpGageMetric", "Metric", 
                                        c("log2FoldChange", "stat", "Shrunken log2FC" = "shrunkLFC"), 
                                        selected = "stat"),
                            checkboxInput("cmpGageSameDir", "Same direction (one-sided)", value = TRUE),
                            actionButton("runCmpGageBtn", "Run GAGE", icon = icon("dna"))
                     ),
                     column(9,
                            tabsetPanel(id = "cmpDownstreamTabs",
                                        tabPanel("GO Barplot",
                                                 uiOutput("cmpGOplotUI"),
                                                 DT::dataTableOutput("cmpGOtable"),
                                                 downloadButton("dl_cmp_go", "Download GO table")
                                        ),
                                        tabPanel("GSEA",
                                                 plotOutput("cmpGseaDotplot", height = "350px"),
                                                 selectizeInput("cmpGseaTerm", "Show enrichment plot for:", choices = NULL),
                                                 plotOutput("cmpGseaEnrichPlot", height = "300px"),
                                                 DT::dataTableOutput("cmpGseaTable"),
                                                 downloadButton("dl_cmp_gsea", "Download GSEA table")
                                        ),
                                        tabPanel("GAGE / Pathview",
                                                 fluidRow(
                                                   
                                                   h5("Upregulated pathways"),
                                                   DT::dataTableOutput("cmpGageUpTable")
                                                 ),
                                                 fluidRow(
                                                   h5("Downregulated pathways"),
                                                   DT::dataTableOutput("cmpGageDownTable")
                                                   
                                                 ),
                                                 hr(),
                                                 fluidRow(
                                                   column(4,
                                                          selectInput("cmpKeggPathway", "Pathway to render:", choices = NULL),
                                                          actionButton("drawCmpPathviewBtn", "Draw Pathview"),
                                                          downloadButton("dl_cmp_pathview", "Download PNG")
                                                   ),
                                                   column(8,
                                                          imageOutput("cmpPathviewImg", height = "500px")
                                                   )
                                                 )
                                        )
                            )
                     )
                   )
          ) # end Compare Contrasts tabPanel
        )
      ),
    )
  )
)

# Define server logic 
server <- function(input, output, session) {
  
  logText <- reactiveVal("")
  
  appendLog <- function(msg) {
    isolate({
      current <- logText()
      logText(paste(current, msg, sep = "\n"))
    })
    # Trigger UI update
    logText(logText())
  }
  
  # Clear the log
  observeEvent(input$clearlogbtn, {
    logText("")
  })
  
  output$log <- renderText({
    logText()
  })
  
  # --- Helper: auto-detect gene ID type from a sample of IDs ---
  # Returns list(orgdb = "ENSEMBL"/"SYMBOL"/"FLYBASE", biomart = "ensembl_gene_id"/...)
  detect_gene_id_type <- function(gene_ids) {
    ids <- head(gene_ids[!is.na(gene_ids) & nzchar(gene_ids)], 200)
    
    # Check what fraction match known Ensembl patterns
    ens_pattern <- "^ENS[A-Z]*G\\d+"
    fb_pattern  <- "^FBgn\\d+"
    # FlyBase annotation IDs (CG = protein-coding, CR = non-coding), optionally
    # with the NCBI RefSeq locus_tag prefix "Dmel_" (stripped at load time).
    cg_pattern  <- "^(Dmel_)?C[GR]\\d+$"
    
    frac_ens <- mean(grepl(ens_pattern, ids))
    frac_fb  <- mean(grepl(fb_pattern, ids))
    frac_cg  <- mean(grepl(cg_pattern, ids))
    
    if (frac_ens > 0.5) {
      return(list(orgdb = "ENSEMBL", biomart = "ensembl_gene_id"))
    } else if (frac_fb > 0.5) {
      return(list(orgdb = "FLYBASE", biomart = "flybase_gene_id"))
    } else if (frac_cg > 0.9) {
      # High threshold on purpose: after symbol conversion, unnamed fly genes
      # keep their CG/CR number as their symbol, so a symbol-keyed table can
      # be a large minority CG/CR. Raw annotation-ID tables are ~100%.
      return(list(orgdb = "FLYBASECG", biomart = "flybasecgid_gene"))
    } else {
      return(list(orgdb = "SYMBOL", biomart = "external_gene_name"))
    }
  }
  
  # Strip the NCBI RefSeq "Dmel_" locus_tag prefix from FlyBase annotation IDs
  # (Dmel_CG17636 -> CG17636) so they match the FLYBASECG keytype in org.Dm.eg.db.
  # Only touches IDs of that exact shape; everything else passes through.
  strip_species_prefix <- function(x) sub("^Dmel_(?=C[GR]\\d+$)", "", x, perl = TRUE)
  
  # Expose whether the uploaded file is a plain count table (not an RDS)
  # Used by the conditionalPanel to show/hide the gene length file input
  output$isPlainCountTable <- reactive({
    req(input$countsFile)
    tolower(tools::file_ext(input$countsFile$name)) != "rds"
  })
  outputOptions(output, "isPlainCountTable", suspendWhenHidden = FALSE)
  
  # Optional gene length table reactive (only relevant for plain count tables)
  gene_lengths_table <- reactive({
    req(input$geneLengthFile)
    path <- input$geneLengthFile$datapath
    ext  <- tolower(tools::file_ext(input$geneLengthFile$name))
    sep  <- if (ext == "csv") "," else "\t"
    tbl  <- read.delim(path, sep = sep, header = TRUE,
                       stringsAsFactors = FALSE, check.names = FALSE)
    # Accept flexible column names: first column = GeneID, second = Length
    # but also honour explicit "GeneID" / "Length" headers
    if (!all(c("GeneID", "Length") %in% colnames(tbl))) {
      colnames(tbl)[1] <- "GeneID"
      colnames(tbl)[2] <- "Length"
    }
    tbl <- tbl[, c("GeneID", "Length")]
    tbl$GeneID <- strip_species_prefix(tbl$GeneID)
    tbl$Length <- as.numeric(tbl$Length)
    validate(need(nrow(tbl) > 0, "Gene length file appears to be empty."))
    tbl
  })
  
  # Load uploaded count data — supports featureCounts .rds OR plain count tables (.csv/.tsv/.txt/.xls)
  # Automatically detects and separates annotation columns (gene_name, gene_length, etc.)
  # from count columns, even when they are interleaved in the same file.
  counts_data <- reactive({
    req(input$countsFile)
    path <- input$countsFile$datapath
    ext  <- tolower(tools::file_ext(input$countsFile$name))
    
    if (ext == "rds") {
      # Original featureCounts RDS path — return as-is
      obj <- readRDS(path)
      # Validate it looks like a featureCounts object
      validate(
        need(!is.null(obj$counts),      "RDS file does not contain a $counts matrix."),
        need(!is.null(obj$annotation),  "RDS file does not contain an $annotation data frame.")
      )
      rownames(obj$counts)   <- strip_species_prefix(rownames(obj$counts))
      obj$annotation$GeneID  <- strip_species_prefix(obj$annotation$GeneID)
      obj$length_source <- "featureCounts annotation"
      return(obj)
    }
    
    # --- Plain count table or featureCounts text output (.csv / .tsv / .txt / .xls) ---
    # .xls files exported from tools like STAR/htseq are often tab-delimited text despite the extension
    sep <- if (ext == "csv") "," else "\t"
    
    # Read the full table, skipping comment lines (featureCounts text output
    # starts with a '# Program:featureCounts ...' header line).
    raw <- read.delim(path, sep = sep, header = TRUE,
                      comment.char = "#", check.names = FALSE,
                      stringsAsFactors = FALSE)
    
    validate(need(nrow(raw) > 0 && ncol(raw) > 0,
                  "Count table appears to be empty. Check file format and delimiter."))
    
    # --- Detect featureCounts text output ---
    # The standard featureCounts summary has columns:
    #   Geneid, Chr, Start, End, Strand, Length, <sample1>, <sample2>, ...
    # With --extraAttributes it may also include gene_id, gene_type, etc.
    # In all cases the first column is 'Geneid' and there are non-numeric
    # annotation columns before the integer count columns.
    #
    # Strategy: identify which columns are numeric (counts) vs character
    # (annotation metadata) and split them apart.
    
    # Known annotation column names (case-insensitive match).
    # These are NEVER count columns even if they contain numbers
    # (e.g. gene_length, gene_start, gene_end, gene_chr with numeric chromosomes).
    fc_annot_names <- c("geneid", "chr", "start", "end", "strand", "length",
                        "gene_id", "gene_type", "gene_name", "gene_biotype",
                        "gene_chr", "gene_start", "gene_end", "gene_strand",
                        "gene_length", "gene_description", "tf_family",
                        "transcript_id", "transcript_biotype")
    
    # Use the first column as gene IDs regardless of its name
    gene_ids <- strip_species_prefix(as.character(raw[[1]]))
    
    # Classify remaining columns as annotation (character/non-numeric) or count (numeric)
    remaining <- raw[, -1, drop = FALSE]
    
    is_count_col <- vapply(seq_along(remaining), function(j) {
      col_name <- tolower(names(remaining)[j])
      col      <- remaining[[j]]
      
      # If the column name matches a known annotation field, it's NOT a count column
      if (col_name %in% fc_annot_names) return(FALSE)
      
      # Otherwise, a count column should be coercible to integer with no (or very few) NAs
      suppressWarnings({
        nums <- as.numeric(col)
      })
      # If >90% parse as finite numbers, treat as a count column
      sum(is.finite(nums)) / length(nums) > 0.9
    }, logical(1))
    
    annot_cols <- remaining[, !is_count_col, drop = FALSE]
    count_cols <- remaining[,  is_count_col, drop = FALSE]
    
    validate(need(ncol(count_cols) > 0,
                  "No numeric count columns detected. Check file format."))
    
    # Build the count matrix
    mat <- as.matrix(count_cols)
    mode(mat) <- "integer"
    rownames(mat) <- gene_ids
    
    # Log what was detected
    if (ncol(annot_cols) > 0) {
      showNotification(paste0("Detected annotation columns in count file. ",
                              "Stripped ", ncol(annot_cols), " annotation column(s): ",
                              paste(names(annot_cols), collapse = ", "), "."),
                       type = "message", duration = 8)
    }
    
    # Handle duplicate gene IDs (can happen when -g gene_name is used)
    if (anyDuplicated(rownames(mat))) {
      n_dup <- sum(duplicated(rownames(mat)))
      showNotification(paste0(n_dup, " duplicate gene IDs found — summing counts."),
                       type = "warning", duration = 8)
      mat <- rowsum(mat, rownames(mat))
      gene_ids <- rownames(mat)
    }
    
    # --- Build annotation data frame ---
    annotation_df <- data.frame(
      GeneID = rownames(mat),
      stringsAsFactors = FALSE
    )
    
    # Store gene_name column if present (for optional Ensembl → symbol conversion)
    gene_name_col <- NULL
    for (candidate in c("gene_name", "GeneName", "gene_symbol", "Symbol")) {
      if (candidate %in% names(annot_cols)) {
        gene_name_col <- candidate
        break
      }
    }
    if (!is.null(gene_name_col)) {
      gn_vec <- as.character(annot_cols[[gene_name_col]])
      # If duplicates were summed, keep first gene_name per unique GeneID
      if (length(gn_vec) != nrow(annotation_df)) {
        gn_df <- data.frame(GeneID = gene_ids, GeneName = gn_vec, stringsAsFactors = FALSE)
        gn_df <- gn_df[!duplicated(gn_df$GeneID), ]
        annotation_df <- dplyr::left_join(annotation_df, gn_df, by = "GeneID")
      } else {
        annotation_df$GeneName <- gn_vec
      }
      showNotification(paste0("Found gene symbol column '", gene_name_col, "' in file."),
                       type = "message", duration = 6)
    }
    
    # Extract gene length from annotation columns if present.
    # Accept common column names: "Length" (featureCounts), "gene_length" (e.g. STAR/htseq exports)
    fc_length_extracted <- FALSE
    length_col_name <- NULL
    for (candidate in c("Length", "gene_length", "length")) {
      if (candidate %in% names(annot_cols)) {
        length_col_name <- candidate
        break
      }
    }
    
    if (!is.null(length_col_name)) {
      len_vec <- as.numeric(annot_cols[[length_col_name]])
      # If there were duplicate gene IDs, average the lengths per unique ID
      if (length(len_vec) != nrow(annotation_df)) {
        len_df <- data.frame(GeneID = gene_ids, Length = len_vec,
                             stringsAsFactors = FALSE)
        len_df <- aggregate(Length ~ GeneID, data = len_df, FUN = mean, na.rm = TRUE)
        annotation_df <- dplyr::left_join(annotation_df, len_df, by = "GeneID")
      } else {
        annotation_df$Length <- len_vec
      }
      fc_length_extracted <- TRUE
      showNotification(paste0("Extracted gene lengths from '", length_col_name, "' column."),
                       type = "message", duration = 6)
    }
    
    # If user uploaded a separate gene-length file, it takes priority
    if (!is.null(input$geneLengthFile)) {
      len_tbl <- gene_lengths_table()
      # Drop any existing Length column to replace with the user-supplied one
      annotation_df$Length <- NULL
      annotation_df <- dplyr::left_join(annotation_df, len_tbl, by = "GeneID")
      n_missing <- sum(is.na(annotation_df$Length))
      if (n_missing > 0) {
        showNotification(
          paste0(n_missing, " gene(s) in the count table had no matching entry in the ",
                 "gene length file and will have NA lengths."),
          type = "warning", duration = 8
        )
      }
    } else if (!fc_length_extracted) {
      annotation_df$Length <- NA_real_
      # Note: gene length status is shown via geneLengthStatusUI in the sidebar
    }
    
    length_source <- if (!is.null(input$geneLengthFile)) {
      "uploaded gene length file"
    } else if (fc_length_extracted) {
      paste0("'", length_col_name, "' column in count file")
    } else {
      NA_character_
    }
    
    list(counts = mat, annotation = annotation_df, length_source = length_source)
  })
  
  # Gene length status indicator
  output$geneLengthStatusUI <- renderUI({
    req(counts_data_with_lengths())
    lengths <- counts_data_with_lengths()$annotation$Length
    has_lengths <- !all(is.na(lengths))
    n_with <- sum(!is.na(lengths))
    n_total <- length(lengths)
    
    if (has_lengths) {
      tags$div(
        style = "padding: 6px 10px; margin-bottom: 8px; border-radius: 4px; background-color: #d4edda; border: 1px solid #c3e6cb;",
        icon("check-circle", style = "color: #28a745;"),
        tags$b(paste0("Gene lengths detected: ", n_with, "/", n_total, " genes.")),
        tags$br(),
        tags$small(paste0("Source: ", counts_data_with_lengths()$length_source, ". ",
                          "Length-bias correction will be applied in GO analysis."))
      )
    } else {
      tags$div(
        style = "padding: 6px 10px; margin-bottom: 8px; border-radius: 4px; background-color: #fff3cd; border: 1px solid #ffc107;",
        icon("exclamation-triangle", style = "color: #856404;"),
        tags$b("No gene lengths found in count file."),
        tags$br(),
        tags$small("GO analysis will run without length-bias correction.",
                   "Upload a GTF (recommended), fetch from Ensembl, or upload a gene length file.")
      )
    }
  })
  
  # ---- External gene length sources (GTF, biomaRt) ----
  gtfLengths     <- reactiveVal(NULL)  # list(tables = named list of data.frames, file = name)
  biomartLengths <- reactiveVal(NULL)  # list(tables = list(data.frame), release = n)
  
  # Strip Ensembl-style version suffixes (ENSG000001.15 -> ENSG000001)
  strip_id_version <- function(x) sub("\\.\\d+$", "", x)
  
  # Given count-table gene IDs and one or more candidate length tables
  # (each a data.frame with GeneID + Length), pick the table/key combination
  # that matches the most IDs (optionally ignoring version suffixes) and
  # return lengths aligned to gene_ids, plus which key was used.
  match_length_tables <- function(gene_ids, tables) {
    # 'unprefixed' lets an NCBI GTF (gene_id "Dmel_CG17636") match the
    # prefix-stripped count-table IDs.
    key_funs <- list(exact = identity, unversioned = strip_id_version,
                     unprefixed = function(x) strip_id_version(strip_species_prefix(x)))
    best <- list(n = 0, lengths = rep(NA_real_, length(gene_ids)), key = NA_character_)
    for (tbl_name in names(tables)) {
      tbl <- tables[[tbl_name]]
      for (kf in names(key_funs)) {
        f   <- key_funs[[kf]]
        idx <- match(f(gene_ids), f(tbl$GeneID))
        n   <- sum(!is.na(idx))
        if (n > best$n) {
          best <- list(n = n, lengths = as.numeric(tbl$Length[idx]),
                       key = switch(kf,
                                    exact       = tbl_name,
                                    unversioned = paste0(tbl_name, ", ignoring version suffixes"),
                                    unprefixed  = paste0(tbl_name, ", ignoring Dmel_ prefix")))
        }
      }
    }
    best
  }
  
  # Read a GTF and compute union-exon length per gene (featureCounts' definition),
  # keyed by gene_id and, where present, gene_name / gene_symbol.
  compute_gtf_lengths <- function(path) {
    exons <- rtracklayer::readGFF(path, version = 2,
                                  tags   = c("gene_id", "gene_name", "gene_symbol"),
                                  filter = list(type = "exon"))
    validate(need(nrow(exons) > 0, "No exon features found in the GTF file."))
    gr <- GenomicRanges::makeGRangesFromDataFrame(as.data.frame(exons),
                                                  keep.extra.columns = TRUE)
    lengths_by <- function(key) {
      k  <- as.character(S4Vectors::mcols(gr)[[key]])
      ok <- !is.na(k) & nzchar(k)
      if (!any(ok)) return(NULL)
      w  <- sum(IRanges::width(GenomicRanges::reduce(split(gr[ok], k[ok]))))
      data.frame(GeneID = names(w), Length = as.numeric(w), stringsAsFactors = FALSE)
    }
    tables <- list(
      "GTF gene_id"     = lengths_by("gene_id"),
      "GTF gene_name"   = lengths_by("gene_name"),
      "GTF gene_symbol" = lengths_by("gene_symbol")
    )
    Filter(Negate(is.null), tables)
  }
  
  observeEvent(input$gtfFile, {
    req(input$gtfFile)
    # Copy to a path with the original file name so .gz is detected reliably
    tmp <- file.path(tempdir(), basename(input$gtfFile$name))
    file.copy(input$gtfFile$datapath, tmp, overwrite = TRUE)
    on.exit(unlink(tmp), add = TRUE)
    
    withProgress(message = "Reading GTF and computing gene lengths...", value = 0.2, {
      tables <- tryCatch(compute_gtf_lengths(tmp), error = function(e) {
        showNotification(paste("Could not read GTF:", conditionMessage(e)),
                         type = "error", duration = 10)
        NULL
      })
      setProgress(1)
    })
    req(length(tables) > 0)
    
    gtfLengths(list(tables = tables, file = input$gtfFile$name))
    n_genes <- max(vapply(tables, nrow, integer(1)))
    showNotification(paste0("GTF: computed union-exon lengths for ", n_genes, " genes."),
                     type = "message", duration = 6)
  })
  
  # Wrapper reactive: overlays GTF- or biomaRt-derived lengths onto counts_data()
  # when the count data has no lengths of its own and no length file was uploaded.
  # Priority: uploaded length file > count-file lengths > GTF > biomaRt.
  counts_data_with_lengths <- reactive({
    cd  <- counts_data()
    gtf <- gtfLengths()
    bm  <- biomartLengths()
    
    if (all(is.na(cd$annotation$Length)) && (!is.null(gtf) || !is.null(bm))) {
      ext <- if (!is.null(gtf)) gtf else bm
      m   <- match_length_tables(cd$annotation$GeneID, ext$tables)
      cd$annotation$Length <- m$lengths
      cd$length_source <- if (!is.null(gtf)) {
        paste0(gtf$file, " (matched on ", m$key, ")")
      } else {
        paste0("Ensembl release ", bm$release, " via biomaRt")
      }
      if (m$n == 0) {
        showNotification("None of the count table's gene IDs matched the length source. Check the IDs/organism.",
                         type = "warning", duration = 8, id = "lengthMatchWarning")
      }
    }
    cd
  })
  
  observeEvent(input$fetchBiomartBtn, {
    req(counts_data())
    
    release <- input$ensemblRelease
    if (!is.numeric(release) || is.na(release)) {
      showNotification("Enter an Ensembl release number.", type = "error")
      return()
    }
    
    withProgress(message = "Connecting to Ensembl biomaRt...", value = 0, {
      incProgress(0.05)
      
      # Map organism selection to biomaRt dataset
      orgdb_name <- isolate(input$organism)
      bm_dataset <- switch(orgdb_name,
                           "org.Hs.eg.db" = "hsapiens_gene_ensembl",
                           "org.Mm.eg.db" = "mmusculus_gene_ensembl",
                           "org.Rn.eg.db" = "rnorvegicus_gene_ensembl",
                           "org.Dm.eg.db" = "dmelanogaster_gene_ensembl",
                           "org.Dr.eg.db" = "drerio_gene_ensembl"
      )
      
      # Determine which biomaRt attribute matches the gene IDs in the count table
      gene_ids <- unique(counts_data()$annotation$GeneID)
      gene_ids <- gene_ids[!is.na(gene_ids) & nzchar(gene_ids)]
      id_type <- detect_gene_id_type(gene_ids)
      bm_gene_attr <- id_type$biomart
      
      # BioMart is no longer served from the current Ensembl site (and the
      # useast/asia mirrors are retired), so query a numbered archive host.
      bm_host <- paste0("https://e", as.integer(release), ".ensembl.org")
      
      # Older biomaRt releases (< 2.68) auto-test www/useast.ensembl.org on first
      # use. Now that BioMart and the useast mirror are retired, that test fails
      # and biomaRt caches the cipher workaround "DEFAULT@SECLEVEL=1", which
      # macOS curl rejects, breaking every later request (archives included).
      # Reset the cached SSL settings to none, as biomaRt >= 2.68 does anyway.
      # (This would also clear a manually set ssl_verifypeer = FALSE.)
      if ("setEnsemblSSL" %in% getNamespaceExports("biomaRt")) {
        suppressWarnings(suppressMessages(
          try(biomaRt::setEnsemblSSL(list()), silent = TRUE)
        ))
      }
      
      tryCatch({
        setProgress(value = 0.05, message = paste0("Connecting to ", bm_host, "..."))
        ensembl <- biomaRt::useEnsembl(biomart = "genes", dataset = bm_dataset, host = bm_host)
        
        # --- Chunked query with progress updates ---
        chunk_size <- 5000
        chunks <- split(gene_ids, ceiling(seq_along(gene_ids) / chunk_size))
        n_chunks <- length(chunks)
        bm_results_list <- vector("list", n_chunks)
        
        for (i in seq_along(chunks)) {
          setProgress(
            value   = 0.1 + 0.8 * (i / n_chunks),
            message = paste0("Querying Ensembl... batch ", i, "/", n_chunks,
                             " (", length(chunks[[i]]), " genes)")
          )
          bm_results_list[[i]] <- biomaRt::getBM(
            attributes = c(bm_gene_attr, "transcript_length"),
            filters    = bm_gene_attr,
            values     = chunks[[i]],
            mart       = ensembl
          )
        }
        
        bm_results <- do.call(rbind, bm_results_list)
        
        setProgress(value = 0.92, message = "Computing median lengths per gene...")
        
        if (is.null(bm_results) || nrow(bm_results) == 0) {
          showNotification("biomaRt returned no results. Check organism selection.",
                           type = "error", duration = 8)
          return()
        }
        
        # Use median transcript length per gene as the length estimate
        colnames(bm_results) <- c("GeneID", "transcript_length")
        gene_lengths <- aggregate(transcript_length ~ GeneID, data = bm_results, FUN = median)
        colnames(gene_lengths) <- c("GeneID", "Length")
        gene_lengths$Length <- round(gene_lengths$Length)
        
        n_matched <- sum(gene_ids %in% gene_lengths$GeneID)
        n_total   <- length(gene_ids)
        
        biomartLengths(list(tables = list("Ensembl" = gene_lengths), release = as.integer(release)))
        
        setProgress(value = 1, message = "Done!")
        showNotification(
          paste0("biomaRt: fetched lengths for ", nrow(gene_lengths),
                 " genes (", n_matched, "/", n_total, " matched to count data)."),
          type = "message", duration = 8
        )
        
      }, error = function(e) {
        showNotification(
          paste0("biomaRt fetch from ", bm_host, " failed: ", conditionMessage(e),
                 " Try another archive release, or upload a GTF instead."),
          type = "error", duration = 12
        )
      })
    })
  })
  
  # ---- Manual group builder ----
  manualGroups <- reactiveVal(data.frame(
    Group = character(0), n = integer(0), stringsAsFactors = FALSE
  ))
  manualConfirmed <- reactiveVal(FALSE)
  
  observeEvent(input$addGroupBtn, {
    req(input$manualGroupName)
    gname <- trimws(input$manualGroupName)
    if (nchar(gname) == 0) {
      showNotification("Please enter a group name.", type = "error")
      return()
    }
    current <- manualGroups()
    if (gname %in% current$Group) {
      showNotification(paste("Group", gname, "already added."), type = "warning")
      return()
    }
    manualGroups(rbind(current, data.frame(Group = gname, n = input$manualGroupN,
                                           stringsAsFactors = FALSE)))
    manualConfirmed(FALSE)
    updateTextInput(session, "manualGroupName", value = "")
  })
  
  observeEvent(input$clearGroupsBtn, {
    manualGroups(data.frame(Group = character(0), n = integer(0),
                            stringsAsFactors = FALSE))
    manualConfirmed(FALSE)
  })
  
  observeEvent(input$confirmGroupsBtn, {
    mg <- manualGroups()
    if (nrow(mg) == 0) {
      showNotification("Add at least one group first.", type = "error")
      return()
    }
    total_n <- sum(mg$n)
    n_cols <- tryCatch(ncol(counts_data()$counts), error = function(e) NA)
    if (!is.na(n_cols) && total_n != n_cols) {
      showNotification(
        paste0("Total samples (", total_n, ") does not match the number of ",
               "count columns (", n_cols, "). Please adjust."),
        type = "error", duration = 8
      )
      return()
    }
    manualConfirmed(TRUE)
    showNotification(paste0("Groups confirmed: ", total_n, " samples across ",
                            nrow(mg), " group(s)."), type = "message")
  })
  
  output$manualGroupsTable <- renderTable({
    mg <- manualGroups()
    if (nrow(mg) == 0) return(NULL)
    # Show preview of sample names
    # One entry per line (<br>) so each column name gets its own row in the cell.
    # Text is HTML-escaped because sanitize.text.function = identity below.
    esc <- htmltools::htmlEscape
    mg$Group <- esc(mg$Group)
    mg$`Sample names` <- vapply(seq_len(nrow(mg)), function(i) {
      paste0(mg$Group[i], seq_len(mg$n[i]), collapse = "<br>")
    }, character(1))
    # Which count columns (in the current Count Columns order) each group receives
    cols <- tryCatch(ordered_col_labels(), error = function(e) NULL)
    if (!is.null(cols)) {
      ends   <- cumsum(mg$n)
      starts <- ends - mg$n + 1
      mg$`Count columns` <- vapply(seq_len(nrow(mg)), function(i) {
        idx <- starts[i]:ends[i]
        idx <- idx[idx <= length(cols)]
        if (length(idx) == 0) "(none left)" else paste(esc(cols[idx]), collapse = "<br>")
      }, character(1))
    }
    mg
  }, sanitize.text.function = identity, digits = 0)
  
  output$manualSampleCountMsg <- renderUI({
    mg <- manualGroups()
    if (nrow(mg) == 0) return(NULL)
    total_n <- sum(mg$n)
    n_cols <- tryCatch(ncol(counts_data()$counts), error = function(e) NA)
    if (!is.na(n_cols)) {
      col <- if (total_n == n_cols) "green" else "red"
      tags$p(style = paste0("color:", col, "; font-weight:bold;"),
             paste0("Total samples: ", total_n, " / ", n_cols, " count columns"))
    } else {
      tags$p(paste0("Total samples: ", total_n, " (upload count data to verify)"))
    }
  })
  
  # Build sample_info data frame from manual groups
  manual_sample_info <- reactive({
    req(manualConfirmed())
    mg <- manualGroups()
    req(nrow(mg) > 0)
    
    rows <- lapply(seq_len(nrow(mg)), function(i) {
      data.frame(
        SampleName = paste0(mg$Group[i], seq_len(mg$n[i])),
        Group      = rep(mg$Group[i], mg$n[i]),
        stringsAsFactors = TRUE
      )
    })
    do.call(rbind, rows)
  })
  
  # Unified sample_info reactive — works in both modes
  sample_info <- reactive({
    if (input$sampleInfoMode == "upload") {
      req(input$sampleInfoFile)
      
      path <- input$sampleInfoFile$datapath
      ext  <- tolower(tools::file_ext(input$sampleInfoFile$name))
      
      # Read based on file extension
      si <- tryCatch({
        if (ext %in% c("xlsx", "xls")) {
          # Excel file
          as.data.frame(readxl::read_excel(path), stringsAsFactors = FALSE)
        } else if (ext == "csv") {
          # Comma-separated
          read_csv(path, col_names = TRUE, skip_empty_rows = TRUE)
        } else {
          # .txt / .tsv — try tab-delimited first
          tmp <- read.delim(path, stringsAsFactors = TRUE, check.names = FALSE)
          # If only 1 column, the file was probably comma-separated despite .txt extension
          if (ncol(tmp) < 2) {
            tmp <- read_csv(path, col_names = TRUE, skip_empty_rows = TRUE)
          }
          tmp
        }
      }, error = function(e) {
        showNotification(
          paste("Could not read sample info file:", e$message,
                "\nExpected a tab/comma-delimited or Excel file with a header row."),
          type = "error", duration = NULL
        )
        NULL
      })
      
      # For Excel imports, convert character columns to factors to match read.delim behaviour
      if (ext %in% c("xlsx", "xls") && !is.null(si)) {
        for (col in names(si)) {
          if (is.character(si[[col]])) si[[col]] <- factor(si[[col]])
        }
      }
      
      validate(need(!is.null(si), "Sample info file could not be parsed. Check the format."))
      validate(need(ncol(si) >= 2,
                    paste0("Sample info has only ", ncol(si), " column(s). ",
                           "Expected at least 2 (e.g. SampleName, Group). ",
                           "Check the delimiter — the file should be tab-separated, ",
                           "comma-separated (.csv), or an Excel file (.xlsx/.xls).")))
      validate(need("SampleName" %in% colnames(si),
                    paste0("Column 'SampleName' not found. Found columns: ",
                           paste(colnames(si), collapse = ", "),
                           ". Check header names and delimiter.")))
      validate(need("Group" %in% colnames(si),
                    paste0("Column 'Group' not found. Found columns: ",
                           paste(colnames(si), collapse = ", "),
                           ". Check header names and delimiter.")))
      
      si
      
    } else {
      req(manualConfirmed())
      manual_sample_info()
    }
  })
  
  # ---- Sample filter UI + filtered reactive ----
  output$sampleFilterUI <- renderUI({
    req(sample_info())
    sn <- as.character(sample_info()$SampleName)
    checkboxGroupInput("selectedSamples", "Include samples:",
                       choices = sn, selected = sn)
  })
  
  filtered_sample_info <- reactive({
    si <- sample_info()
    req(si)
    sel <- input$selectedSamples
    if (is.null(sel)) return(si)
    out <- si[as.character(si$SampleName) %in% sel, , drop = FALSE]
    validate(need(nrow(out) >= 2, "Please keep at least 2 samples selected."))
    out
  })
  
  # Tell UI when both files are ready
  inputs_ready <- reactive({
    has_counts <- !is.null(input$countsFile)
    has_info   <- if (input$sampleInfoMode == "upload") {
      !is.null(input$sampleInfoFile)
    } else {
      isTRUE(manualConfirmed())
    }
    has_counts && has_info
  })
  output$inputsReady <- inputs_ready
  outputOptions(output, "inputsReady", suspendWhenHidden = FALSE)
  
  # The main tab set appears as soon as count data is uploaded, so the Count
  # Columns tab can be used before sample info exists; the analysis tabs stay
  # hidden until sample info is ready too.
  output$hasCounts <- reactive({ !is.null(input$countsFile) })
  outputOptions(output, "hasCounts", suspendWhenHidden = FALSE)
  
  analysis_tabs <- c("Input Preview", "Sample Info", "PCA", "Other QC", "DE Results", "Heatmap", "GO", "GSEA", "GAGE (KEGG)", "Standard volcano plot", "Interactive Volcano Plot", "Explore Gene Sets", "Boxplot", "Compare Contrasts")
  observe({
    ready <- inputs_ready()
    for (tb in analysis_tabs) {
      if (ready) showTab("mainTabs", tb) else hideTab("mainTabs", tb)
    }
    if (!ready) updateTabsetPanel(session, "mainTabs", selected = "countCols")
  })
  
  # Reactive to get unique group names
  group_levels <- reactive({
    req(filtered_sample_info())
    unique(as.character(filtered_sample_info()$Group))
  })
  
  observeEvent(filtered_sample_info(), {
    updateSelectInput(session, "groupOrder",
                      choices = group_levels(),
                      selected = group_levels())
  })
  
  # UI to specify the order of those groups
  output$groupOrderUI <- renderUI({
    req(group_levels())
    selectInput("groupOrder", "Specify group order:",
                choices = group_levels(),
                selected = group_levels(),
                multiple = TRUE)
  })
  
  # Populate contrast options dynamically
  
  output$contrastSelectUI <- renderUI({
    req(input$groupOrder)
    
    # Ensure at least 2 levels to contrast
    if (length(input$groupOrder) < 2) {
      return(h4("Please select at least 2 groups."))
    }
    
    tagList(
      selectInput("contrastNumerator", "Compare (numerator):", choices = input$groupOrder),
      selectInput("contrastDenominator", "Against (denominator):", choices = input$groupOrder)
    )
  })
  
  observeEvent(input$groupOrder, {
    updateSelectInput(session, "contrastNumerator",
                      choices = input$groupOrder,
                      selected = tail(input$groupOrder, 1))  # or whatever default
    updateSelectInput(session, "contrastDenominator",
                      choices = input$groupOrder,
                      selected = head(input$groupOrder, 1))
  })
  
  # ---- Count Columns tab: preview and reorder raw count columns ----
  # Column order is stored as integer positions into the uploaded matrix, so
  # duplicate or awkward column names can't cause ambiguity.
  # Display-only short names: drop directory and featureCounts/Rsubread suffixes
  # (e.g. "x/y/S1.fastq.gz.subread.BAM" -> "S1"); full names are kept for matching.
  short_col_name <- function(x) {
    sub("(\\.(fastq|fq))?(\\.gz)?(\\.subread)?(\\.sorted)?\\.bam$", "",
        basename(x), ignore.case = TRUE)
  }
  
  colOrder        <- reactiveVal(NULL)  # integer positions, in display order
  colOrderVersion <- reactiveVal(0)     # bumped to force the drag list to re-render
  
  raw_col_names <- reactive({
    # Evaluate counts_data() on its own first: if no file is uploaded its req()
    # must cancel quietly, but inside colnames()/ncol() (S4 generics once
    # Bioconductor is loaded) the silent condition gets rethrown as a real error.
    counts <- counts_data()$counts
    cn <- colnames(counts)
    if (is.null(cn)) cn <- paste0("Column", seq_len(ncol(counts)))
    cn
  })
  
  set_col_order <- function(ord) {
    colOrder(ord)
    colOrderVersion(isolate(colOrderVersion()) + 1)
  }
  
  # New count file -> reset to file order
  observeEvent(counts_data(), {
    set_col_order(seq_along(raw_col_names()))
  })
  
  observeEvent(input$colOrderReset, {
    req(raw_col_names())
    set_col_order(seq_along(raw_col_names()))
  })
  
  observeEvent(input$colOrderAlpha, {
    req(raw_col_names())
    set_col_order(stringr::str_order(short_col_name(raw_col_names()), numeric = TRUE))
  })
  
  # Drag-and-drop list. Re-rendered only on load/reset/sort (not on every drag),
  # so dragging stays smooth; the list's own state is read back below.
  output$countColOrderUI <- renderUI({
    colOrderVersion()
    cn  <- isolate(raw_col_names())
    ord <- isolate(colOrder())
    req(cn, ord)
    labels <- setNames(as.list(paste0(short_col_name(cn[ord]))), as.character(ord))
    sortable::rank_list(
      text     = "Drag to reorder columns:",
      labels   = labels,
      input_id = "countColOrder"
    )
  })
  
  observeEvent(input$countColOrder, {
    ord <- suppressWarnings(as.integer(input$countColOrder))
    n   <- length(raw_col_names())
    if (length(ord) == n && !anyNA(ord) && setequal(ord, seq_len(n))) colOrder(ord)
  })
  
  # Short column names in the current order (used by the manual group table)
  ordered_col_labels <- reactive({
    cn  <- raw_col_names()
    ord <- colOrder()
    req(length(ord) == length(cn))
    short_col_name(cn[ord])
  })
  
  output$countColSummary <- DT::renderDataTable({
    counts <- counts_data()$counts
    cn     <- raw_col_names()
    ord    <- colOrder()
    req(length(ord) == ncol(counts))
    
    df <- data.frame(
      Position      = seq_along(ord),
      Column        = short_col_name(cn[ord]),
      `File order`  = ord,
      `Total counts` = format(colSums(counts)[ord], big.mark = ","),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    if (any(df$Column != cn[ord])) df$`Original name` <- cn[ord]
    
    # Show the labels manual groups would assign, by position
    if (input$sampleInfoMode == "manual") {
      mg <- manualGroups()
      if (nrow(mg) > 0) {
        lab <- unlist(lapply(seq_len(nrow(mg)), function(i) paste0(mg$Group[i], seq_len(mg$n[i]))))
        grp <- rep(mg$Group, mg$n)
        k   <- seq_len(min(length(lab), nrow(df)))
        df$`Manual group` <- NA_character_; df$`Manual group`[k] <- grp[k]
        df$`Sample name`  <- NA_character_; df$`Sample name`[k]  <- lab[k]
      }
    }
    
    DT::datatable(df, rownames = FALSE,
                  options = list(pageLength = 25, dom = "tip", scrollX = TRUE))
  })
  
  output$countColPreview <- DT::renderDataTable({
    counts <- counts_data()$counts
    ord    <- colOrder()
    req(length(ord) == ncol(counts))
    prev <- head(counts[, ord, drop = FALSE], 10)
    colnames(prev) <- short_col_name(raw_col_names()[ord])
    prev <- data.frame(GeneID = rownames(prev), prev, check.names = FALSE)
    DT::datatable(prev, rownames = FALSE,
                  options = list(dom = "t", scrollX = TRUE, ordering = FALSE))
  })
  
  # ---- Align count columns to sample info (by name wherever possible) ----
  #
  # Two stages, so that changing the sample filter does not re-run the name
  # matching (and re-fire its notification):
  #   named_counts()   counts_data() + sample_info()  -> counts with columns
  #                    renamed to SampleName, in sample-sheet order
  #   aligned_counts() named_counts() + filtered_sample_info() -> list(counts,
  #                    col_data) subset to the selected samples, with
  #                    rownames(col_data) = SampleName so DESeqDataSetFromMatrix()
  #                    will itself error on any misalignment.
  #
  # Matching order (first that matches EVERY sample wins):
  #   1. SampleName vs count column names
  #   2. FileName column (if present, e.g. BAM names for a featureCounts RDS)
  #      vs count column names
  #   Each is tried exactly, then ignoring directory / ".bam" suffix / case, then
  #   additionally allowing for make.names()-mangled names.
  #   3. Nothing matches at all (manual groups, unnamed columns) -> column order,
  #      with a warning in upload mode
  #   4. Some samples match but not all -> stop, listing the unmatched ones
  
  # Normalise a file/column name for matching: drop directory, .bam, case
  norm_sample_name <- function(x) {
    tolower(sub("\\.bam$", "", basename(as.character(x)), ignore.case = TRUE))
  }
  
  # Match `keys` to `cols` under progressively looser normalisations.
  # Returns list(idx, n_matched, unmatched): idx is an integer index into cols
  # (one per key) if every key matches a unique column, otherwise NULL.
  match_sample_keys <- function(keys, cols) {
    if (is.null(cols)) return(list(idx = NULL, n_matched = 0, unmatched = keys))
    variants <- list(
      function(x) as.character(x),
      norm_sample_name,
      function(x) norm_sample_name(make.names(basename(as.character(x))))
    )
    best <- list(idx = NULL, n_matched = 0, unmatched = keys)
    for (f in variants) {
      cc <- f(cols)
      if (anyDuplicated(cc)) next
      idx <- match(f(keys), cc)
      if (!anyNA(idx)) return(list(idx = idx, n_matched = length(idx), unmatched = character(0)))
      if (sum(!is.na(idx)) > best$n_matched) {
        best <- list(idx = NULL, n_matched = sum(!is.na(idx)), unmatched = keys[is.na(idx)])
      }
    }
    best
  }
  
  named_counts <- reactive({
    counts <- counts_data()$counts
    si     <- sample_info()
    sn     <- as.character(si$SampleName)
    
    validate(need(!anyDuplicated(sn),
                  paste0("Duplicate SampleName(s) in sample info: ",
                         paste(unique(sn[duplicated(sn)]), collapse = ", "))))
    
    m   <- match_sample_keys(sn, colnames(counts))
    how <- "SampleName"
    
    if (is.null(m$idx) && "FileName" %in% names(si)) {
      m_fn <- match_sample_keys(as.character(si$FileName), colnames(counts))
      if (!is.null(m_fn$idx) || m_fn$n_matched > m$n_matched) {
        m   <- m_fn
        how <- "FileName"
      }
    }
    
    if (!is.null(m$idx)) {
      # Every sample matched by name: reorder to sample-sheet order and rename
      counts <- counts[, m$idx, drop = FALSE]
      colnames(counts) <- sn
      appendLog(paste0("Matched ", length(sn), " samples to count columns by ", how, "."))
      return(counts)
    }
    
    if (m$n_matched > 0) {
      validate(need(FALSE,
                    paste0("Only ", m$n_matched, " of ", length(sn), " samples could be matched to ",
                           "count columns by ", how, ". Unmatched: ",
                           paste(m$unmatched, collapse = ", "),
                           ". Check for typos or mismatched naming.")))
    }
    
    # Nothing matched at all: fall back to column order
    validate(need(ncol(counts) == length(sn),
                  paste0("Sample names don't match the count column names, and the number ",
                         "of samples (", length(sn), ") differs from the number of count ",
                         "columns (", ncol(counts), "). Cannot align samples.")))
    if (isolate(input$sampleInfoMode) == "upload") {
      showNotification(
        paste0("Neither SampleName", if ("FileName" %in% names(si)) " nor FileName" else "",
               " matched the count file column names; assigning samples by column order. ",
               "Check this is correct."),
        type = "warning", duration = 10, id = "sampleAlignWarning")
    }
    # Use the order set on the Count Columns tab (file order by default)
    ord <- colOrder()
    if (length(ord) == ncol(counts) && setequal(ord, seq_len(ncol(counts)))) {
      counts <- counts[, ord, drop = FALSE]
    }
    appendLog("Samples assigned to count columns by position (Count Columns tab order; no name match).")
    colnames(counts) <- sn
    counts
  })
  
  aligned_counts <- reactive({
    counts <- named_counts()
    
    col_data <- as.data.frame(filtered_sample_info(), stringsAsFactors = FALSE)
    col_data$SampleName <- as.character(col_data$SampleName)
    rownames(col_data)  <- col_data$SampleName
    
    # Subset AND reorder count columns to match the selected sample-info rows
    counts <- counts[, col_data$SampleName, drop = FALSE]
    
    list(counts = counts, col_data = col_data)
  })
  
  # Preview count data input
  output$previewTable <- renderTable({
    counts <- aligned_counts()$counts
    head_df <- head(counts)
    head_df <- cbind(GeneID = rownames(head_df), head_df)
    head_df
  })
  
  # Preview sample info
  output$sampleInfo <- renderTable({
    filtered_sample_info()
  })
  
  output$convertToSymbolUI <- renderUI({
    req(counts_data())
    gene_ids <- counts_data()$annotation$GeneID
    id_type <- detect_gene_id_type(gene_ids)
    
    if (id_type$orgdb != "SYMBOL") {
      id_label <- switch(id_type$orgdb,
                         FLYBASECG = "FlyBase CG/CR",
                         id_type$orgdb)  # "ENSEMBL" or "FLYBASE"
      tagList(
        checkboxInput("convertToSymbol",
                      paste0("Convert ", id_label, " IDs to gene symbols?"),
                      value = TRUE),
        helpText(paste0("Detected ", id_label, " identifiers. Ticking this will map them to gene symbols for readability."))
      )
    }
  })
  
  
  analysisResults <- eventReactive(input$analyzeBtn, {
    withProgress(message = "Running RNA-seq analysis", value = 0, {
      orgdb_name <- isolate(input$organism)
      orgdb <- isolate(get(orgdb_name))
      
      fc <- counts_data_with_lengths()
      
      # Decide what your GeneID column represents
      id_type <- detect_gene_id_type(fc$annotation$GeneID)
      from_type <- id_type$orgdb
      
      # Map -> ENTREZ, keep it clean and 1:1 on the input id
      symbol_to_entrez <- clusterProfiler::bitr(
        fc$annotation$GeneID,
        fromType = from_type,
        toType   = "ENTREZID",
        OrgDb    = orgdb
      ) |>
        dplyr::filter(!is.na(ENTREZID)) |>
        dplyr::distinct(.data[[from_type]], .keep_all = TRUE)
      
      # Join using the correct key name for the mapping table
      fc$annotation <- dplyr::left_join(
        fc$annotation,
        symbol_to_entrez,
        by = c("GeneID" = from_type)
      )
      
      # Proceed
      # Count columns aligned to sample info by name (see aligned_counts()),
      # already subset to the selected samples and in sample-info row order.
      ac       <- aligned_counts()
      counts   <- ac$counts
      col_data <- ac$col_data
      
      # set group levels
      col_data$Group <- factor(col_data$Group, levels = isolate(input$groupOrder))
      
      appendLog("Running DESeq2 analysis...")
      showNotification("Running DESeq2 analysis...", type="message")
      incProgress(0.1)
      
      # Remove any genes with NA counts
      na_rows <- rowSums(is.na(counts)) > 0
      if (any(na_rows)) {
        appendLog(paste("Removing", sum(na_rows), "genes with NA counts."))
        counts <- counts[!na_rows, ]
      }
      
      
      # Create DESEq2 data set
      appendLog("Creating DESeqDataSet...")
      showNotification("Creating DESeqDataSet...", type="message")
      dds <- DESeqDataSetFromMatrix(
        countData = counts,
        colData = col_data,
        design = ~ Group
      )
      
      # Convert non-symbol identifiers to gene symbols if checkbox ticked
      if (isTRUE(isolate(input$convertToSymbol)) && from_type != "SYMBOL") {
        appendLog(paste0("Converting ", from_type, " IDs to gene symbols..."))
        showNotification(paste0("Converting ", from_type, " → gene symbols..."), type = "message")
        
        # Prefer embedded gene names from the file (e.g. gene_name column) over mapIds,
        # since the file's own annotation matches its own IDs exactly.
        if ("GeneName" %in% names(fc$annotation)) {
          name_map <- setNames(fc$annotation$GeneName, fc$annotation$GeneID)
          gene_symbols <- name_map[rownames(dds)]
          # Treat entries where GeneName == GeneID (i.e. no real symbol) as NA
          gene_symbols[gene_symbols == names(gene_symbols)] <- NA_character_
          appendLog("Using embedded gene names from the count file.")
        } else {
          gene_symbols <- mapIds(
            orgdb,
            keys = rownames(dds),
            column = "SYMBOL",
            keytype = from_type,
            multiVals = "first"
          )
        }
        
        # FlyBase annotation IDs: keep the CG/CR ID where no symbol maps
        # (mostly non-coding CR genes) rather than dropping the gene.
        if (from_type == "FLYBASECG") {
          no_sym <- is.na(gene_symbols)
          gene_symbols[no_sym] <- rownames(dds)[no_sym]
          if (any(no_sym)) {
            appendLog(paste0("Kept ", sum(no_sym), " CG/CR IDs with no symbol mapping as-is."))
          }
        }
        
        # Drop any rows with NA gene symbols
        keep_idx <- !is.na(gene_symbols)
        n_dropped <- sum(!keep_idx)
        dds <- dds[keep_idx, ]
        rownames(dds) <- gene_symbols[keep_idx]
        
        
        # Handle any duplicates introduced by the symbol mapping
        if (anyDuplicated(rownames(dds))) {
          n_dup <- sum(duplicated(rownames(dds)))
          appendLog(paste0("Resolving ", n_dup, " duplicate gene symbols (keeping highest-count row)."))
          # Keep the row with the highest total count for each symbol
          total_counts <- rowSums(counts(dds))
          keep_order <- order(total_counts, decreasing = TRUE)
          dds <- dds[keep_order, ]
          dds <- dds[!duplicated(rownames(dds)), ]
        }
        
        if (n_dropped > 0) {
          appendLog(paste0("Dropped ", n_dropped, " genes with no symbol mapping."))
          showNotification(paste0("Dropped ", n_dropped, " genes with no symbol mapping."),
                           type = "warning", duration = 6)
        }
        appendLog(paste0("Converted to symbols. ", nrow(dds), " genes remaining."))
      }
      
      if (isTRUE(isolate(input$filterLncRNA))) {
        appendLog("Filtering out lncRNAs (keeping protein-coding only)...")
        showNotification("Filtering out lncRNAs...", type="message")
        
        # Determine the current ID format from the dds rownames
        # (may have changed after FlyBase → Symbol conversion above)
        current_keytype <- detect_gene_id_type(rownames(dds))$orgdb
        
        # Map rownames to their Gene Type using the selected OrgDb
        gene_types <- mapIds(
          orgdb,
          keys = rownames(dds),
          column = "GENETYPE",
          keytype = current_keytype,
          multiVals = "first"
        )
        
        # Keep ONLY genes explicitly annotated as protein-coding
        keep_coding <- which(gene_types == "protein-coding")
        
        if (length(keep_coding) > 0) {
          dds <- dds[keep_coding, ]
          appendLog(paste("Kept", length(keep_coding), "protein-coding genes."))
        } else {
          appendLog("Warning: No protein-coding genes found. Skipping lncRNA filter.")
          showNotification("Warning: No protein-coding genes found. Skipping filter.", type="warning")
        }
      }
      incProgress(0.1)
      
      # Store unfiltered dds object for QC
      unfiltered_dds <- dds
      
      filt <- isTRUE(input$filterlow)
      
      if (filt) {
        # filter our low counts
        appendLog("Filtering low-expression genes...")
        showNotification("Filtering low-expression genes...", type="message")
        keep <- edgeR::filterByExpr(counts(dds), group = dds$Group)
        
        dds <- dds[keep,]
      }
      
      incProgress(0.1)
      
      appendLog("Running DESeq()...")
      showNotification("Running DESeq()...", type="message")
      dds <- DESeq(dds)
      
      incProgress(0.2)
      
      appendLog("Getting results...")
      showNotification("Getting results...", type="message")
      
      # Build filtering arguments
      filter_choice <- isolate(input$deseqfilter)
      filter_args <- list(
        dds,
        lfcThreshold = isolate(input$lfcThreshold),
        altHypothesis = "greaterAbs",
        alpha = isolate(input$padjThreshold),
        contrast = c("Group", isolate(input$contrastNumerator), isolate(input$contrastDenominator))
      )
      
      if (filter_choice == "ihw") {
        filter_args$independentFiltering <- TRUE
        filter_args$filterFun <- ihw
        appendLog("Using IHW for p-value adjustment.")
      } else if (filter_choice == "default") {
        filter_args$independentFiltering <- TRUE
        appendLog("Using DESeq2 independent filtering.")
      } else {
        filter_args$independentFiltering <- FALSE
        appendLog("No independent filtering applied.")
      }
      
      res <- do.call(results, filter_args)
      
      message("filterThreshold = ", metadata(res)$filterThreshold)
      
      # ---- LFC shrinkage (optional) ----
      res_shrunk <- NULL
      if (isTRUE(isolate(input$applyLfcShrink))) {
        shrink_method <- isolate(input$shrinkMethod)
        appendLog(paste0("Applying LFC shrinkage (method: ", shrink_method, ")..."))
        showNotification(paste0("Applying LFC shrinkage (", shrink_method, ")..."), type = "message")
        
        res_shrunk <- tryCatch({
          lfcShrink(
            dds,
            contrast = c("Group", isolate(input$contrastNumerator), isolate(input$contrastDenominator)),
            type     = shrink_method,
            lfcThreshold = input$lfcThreshold,
            svalue   = (shrink_method == "ashr"),
            res      = res
          )
        }, error = function(e) {
          showNotification(paste("LFC shrinkage failed:", e$message), type = "error", duration = 8)
          appendLog(paste("LFC shrinkage failed:", e$message))
          NULL
        })
        
        if (!is.null(res_shrunk)) {
          appendLog("LFC shrinkage applied successfully.")
        }
      }
      
      # Match your UI thresholds in the summary
      sum_txt <- paste(
        capture.output(summary(res, alpha = isolate(input$padjThreshold))),
        collapse = "\n"
      )
      appendLog("DESeq2 results summary:")
      appendLog(sum_txt)  
      
      incProgress(0.1)
      
      appendLog("Computing vst...")
      showNotification("Computing vst...", type="message")
      
      # Two variance-stabilised matrices:
      #  - vsd_qc (blind = TRUE): unsupervised QC — PCA, scree, loadings,
      #    most-variable-genes heatmap. Ignores the design so it can't bias QC.
      #  - vsd (blind = FALSE): downstream plots of DE genes — DE heatmap,
      #    boxplots, VST download. Uses the design-aware dispersion trend already
      #    fitted by DESeq(), avoiding over-shrinkage when the treatment effect is
      #    large (per the DESeq2 vignette). It does not use group labels directly.
      vsd_qc <- vst(dds, blind = TRUE)
      vsd    <- vst(dds, blind = FALSE)
      
      incProgress(0.1)
      
      # Create res object with rownames being ENTREZIDs
      
      # Get gene symbols from DESeq2 results (res)
      uni_gene_symbols <- rownames(res)  # Get gene symbols from DESeq2 results
      
      # Map gene symbols to Entrez IDs using bitr
      
      # Map gene IDs from DESeq2 results to Entrez IDs
      # Detect from rownames(res) since these may differ from original GeneIDs
      # (e.g. after FlyBase → Symbol conversion)
      from_type <- detect_gene_id_type(rownames(res))$orgdb
      
      
      uni_entrez_ids <- clusterProfiler::bitr(
        uni_gene_symbols,
        fromType = from_type,
        toType   = "ENTREZID",
        OrgDb    = orgdb
      )
      
      # Merge the DESeq2 results (res) with the Entrez IDs 
      res_entrez <- merge(as.data.frame(res), uni_entrez_ids, by.x = "row.names", by.y = from_type)
      
      # rename the first column to "GeneIDs"
      res_entrez <- res_entrez %>% rename(GeneIDs = Row.names)
      
      # Add gene length information
      
      m <- match(res_entrez$ENTREZID, fc$annotation$ENTREZID)
      gene_lengths <- as.numeric(fc$annotation$Length[m])
      
      # Step 2: Create a named vector of gene lengths, where the names are the ENTREZ IDs
      names(gene_lengths) <- res_entrez$ENTREZID
      
      
      # Step 3: Add the gene_length column back to your 'res_entrez' data frame if needed
      res_entrez <- cbind(res_entrez, gene_lengths)
      
      # Step 4: Add shrunken LFC and s-value columns if shrinkage was applied
      if (!is.null(res_shrunk)) {
        shrunk_df <- data.frame(
          GeneIDs   = rownames(res_shrunk),
          shrunkLFC = res_shrunk$log2FoldChange,
          stringsAsFactors = FALSE
        )
        # ashr produces s-values (probability the sign of the LFC is wrong);
        # normal produces standard padj. Include whichever is present.
        if ("svalue" %in% colnames(res_shrunk)) {
          shrunk_df$svalue <- res_shrunk$svalue
          appendLog("Shrunken LFC and s-value columns added to results table.")
        } else {
          appendLog("Shrunken LFC column added to results table.")
        }
        res_entrez <- dplyr::left_join(res_entrez, shrunk_df, by = "GeneIDs")
      }
      
      appendLog("PCA analysis...")
      showNotification("PCA analysis...", type="message")
      
      # PCA on blind vst (unsupervised QC)
      mat <- assay(vsd_qc)
      pcDat <- prcomp(t(mat), center = TRUE, scale. = FALSE)
      percentVar <- round(100 * (pcDat$sdev^2 / sum(pcDat$sdev^2)), 1)
      
      # Convert PCA results to a dataframe
      pca_df <- as.data.frame(pcDat$x)
      # Take labels from the object itself so they always match the PCA rows
      pca_df$SampleName <- colnames(vsd_qc)
      pca_df$Group      <- colData(vsd_qc)$Group
      
      
      incProgress(0.2)
      
      
      appendLog("Analysis complete.")
      showNotification("Analysis complete.", type="message")
      
    })
    # Output from reactive expression
    list(dds = dds, res = res, res_shrunk = res_shrunk, vsd = vsd, vsd_qc = vsd_qc, pca_df = pca_df, percentVar = percentVar,
         res_entrez = res_entrez, unfiltered_dds = unfiltered_dds, pcDat = pcDat)
    
  })
  
  ####----PCA----####
  
  
  # PCA plot
  # Update PC axis selectors based on available PCs
  observeEvent(analysisResults(), {
    req(analysisResults())
    pca_df <- analysisResults()$pca_df
    pc_cols <- grep("^PC\\d+$", names(pca_df), value = TRUE)
    updateSelectInput(session, "pcaXaxis", choices = pc_cols, selected = "PC1")
    updateSelectInput(session, "pcaYaxis", choices = pc_cols, selected = "PC2")
  })
  
  output$pcaPlot <- renderPlot({
    req(analysisResults())
    pca_df <- analysisResults()$pca_df
    percentVar <- analysisResults()$percentVar
    
    pc_x <- input$pcaXaxis
    pc_y <- input$pcaYaxis
    req(pc_x %in% names(pca_df), pc_y %in% names(pca_df))
    
    # Extract PC indices for labelling
    pc_x_idx <- as.integer(sub("PC", "", pc_x))
    pc_y_idx <- as.integer(sub("PC", "", pc_y))
    
    n_grps <- length(unique(pca_df$Group))
    shape_vals <- rep(21:25, length.out = n_grps)
    
    ggplot(pca_df, aes(x = .data[[pc_x]], y = .data[[pc_y]], fill = Group, shape = Group)) +
      geom_point(size = input$pointsize) +
      geom_text_repel(aes(label = SampleName), size = input$labelsize,
                      box.padding = 1,
                      point.padding = 1,
                      min.segment.length = 0,
                      max.overlaps = Inf,
                      segment.size = if (input$labelsize == 0) 0 else 0.5) +
      scale_shape_manual(values = shape_vals) +
      guides(fill = guide_legend(override.aes = list(shape = 22))) +
      theme_minimal() +
      theme(
        legend.title = element_text(face = "bold", size = input$legendtitlesize),
        legend.text = element_text(size = input$legendtextsize),
        axis.text = element_text(face = "bold", size = input$axistextsize),
        axis.title = element_text(face = "bold", size = input$axistitlesize)
      )+
      labs(
        title = "PCA Plot of RNA-seq Samples",
        x = paste0(pc_x, " (", percentVar[pc_x_idx], "% variance)"),
        y = paste0(pc_y, " (", percentVar[pc_y_idx], "% variance)")
      )
  })
  
  # Elbow / Scree plot
  output$elbowPlot <- renderPlot({
    req(analysisResults())
    percentVar <- analysisResults()$percentVar
    
    n_pcs <- length(percentVar)
    elbow_df <- data.frame(
      PC = factor(paste0("PC", seq_len(n_pcs)), levels = paste0("PC", seq_len(n_pcs))),
      PercentVariance = percentVar
    )
    
    ggplot(elbow_df, aes(x = PC, y = PercentVariance, group = 1)) +
      geom_line(colour = "#2166ac", linewidth = 0.8) +
      geom_point(size = 3, colour = "#2166ac") +
      theme_minimal(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_text(face = "bold")
      ) +
      labs(
        title = "Scree Plot",
        x = "Principal Component",
        y = "% Variance Explained"
      )
  })
  
  pc_loadings_df <- reactive({
    req(analysisResults())
    rot <- analysisResults()$pcDat$rotation
    pc  <- input$pcChoice
    data.frame(
      Gene       = rownames(rot),
      Loading    = rot[, pc],
      PctVarPC   = (rot[, pc]^2) * 100,
      stringsAsFactors = FALSE
    )
  })
  
  output$pcLoadingPlot <- renderPlot({
    df <- pc_loadings_df()
    n  <- input$pcTopN
    top_pos <- df[order(df$Loading, decreasing = TRUE), ][1:n, ]
    top_neg <- df[order(df$Loading, decreasing = FALSE), ][1:n, ]
    plot_df <- rbind(top_pos, top_neg)
    plot_df$End <- ifelse(plot_df$Loading > 0,
                          paste0("+", input$pcChoice),
                          paste0("-", input$pcChoice))
    
    ggplot(plot_df, aes(x = reorder(Gene, Loading), y = Loading, colour = End)) +
      geom_segment(aes(xend = Gene, yend = 0)) +
      geom_point(size = 4) +
      coord_flip() +
      theme_minimal(base_size = 14) +
      labs(x = NULL, y = paste("Loading on", input$pcChoice),
           title = paste("Top genes driving", input$pcChoice))
  })
  
  output$pcLoadingTable <- DT::renderDataTable({
    df <- pc_loadings_df()
    df <- df[order(abs(df$Loading), decreasing = TRUE), ]
    DT::datatable(df, options = list(pageLength = 20), rownames = FALSE) |>
      DT::formatRound(c("Loading", "PctVarPC"), 4)
  })
  
  output$dl_pc_loadings <- downloadHandler(
    filename = function() paste0("pca_loadings_", input$pcChoice, ".csv"),
    content  = function(f) readr::write_csv(pc_loadings_df(), f)
  )
  
  
  # Download VSD count matrix
  output$dl_vsd <- downloadHandler(
    filename = function() "vst_normalised_count_matrix.csv",
    content  = function(f) {
      req(analysisResults())
      vsd <- analysisResults()$vsd
      vsd_matrix <- assay(vsd)
      if (is.null(vsd_matrix)) return()
      vsd_matrix <- as_tibble(vsd_matrix, rownames = "GeneID")
      readr::write_csv(vsd_matrix, f)
    }
  )
  
  ####----Other QC Plots----####
  
  # Density count distribution plot (unfiltered)
  output$density_unfiltered <- renderPlot({
    req(analysisResults())
    unfiltered_dds <- analysisResults()$unfiltered_dds
    
    # Extract counts and pivot to long format
    count_mat <- counts(unfiltered_dds)
    col_dat   <- as.data.frame(colData(unfiltered_dds))
    
    long_df <- as.data.frame(count_mat) |>
      tibble::rownames_to_column("gene") |>
      tidyr::pivot_longer(-gene, names_to = "sample", values_to = "counts") |>
      dplyr::left_join(
        col_dat |> tibble::rownames_to_column("sample") |> dplyr::select(sample, Group),
        by = "sample"
      )
    
    ggplot(long_df, aes(x = counts + 1, group = sample, color = Group)) +
      geom_density() +
      scale_x_log10() +
      theme_minimal() +
      scale_colour_colorblind()
  })
  
  # Density count distribution plot (filtered)
  output$density_filtered <- renderPlot({
    req(analysisResults())
    filtered_dds <- analysisResults()$dds
    
    # Extract counts and pivot to long format
    count_mat <- counts(filtered_dds)
    col_dat   <- as.data.frame(colData(filtered_dds))
    
    long_df <- as.data.frame(count_mat) |>
      tibble::rownames_to_column("gene") |>
      tidyr::pivot_longer(-gene, names_to = "sample", values_to = "counts") |>
      dplyr::left_join(
        col_dat |> tibble::rownames_to_column("sample") |> dplyr::select(sample, Group),
        by = "sample"
      )
    
    ggplot(long_df, aes(x = counts + 1, group = sample, color = Group)) +
      geom_density() +
      scale_x_log10() +
      theme_minimal() +
      scale_colour_colorblind()
  })
  
  
  # QC: Library size barplot 
  
  output$libSizePlot <- renderPlot({
    req(analysisResults())
    dds <- analysisResults()$unfiltered_dds
    
    lib_df <- data.frame(
      Sample = colnames(dds),
      Group  = as.character(colData(dds)$Group),
      LibSize = colSums(counts(dds))
    )
    # Preserve sample order from the data
    lib_df$Sample <- factor(lib_df$Sample, levels = lib_df$Sample)
    
    ggplot(lib_df, aes(x = Sample, y = LibSize / 1e6, fill = Group)) +
      geom_col() +
      scale_fill_colorblind() +
      theme_minimal(base_size = 13) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold")) +
      labs(x = NULL, y = "Library size (millions of reads)", title = "Total counts per sample")
  })
  
  
  # Histogram of p-values
  
  output$pvalueplot <- renderPlot({
    req(analysisResults())
    
    res <- analysisResults()$res
    
    res_df <- as.data.frame(res)
    
    ggplot(res_df[!is.na(res_df$pvalue), ], aes(x = pvalue)) +
      geom_histogram(alpha=.5, position='identity', bins = 50) +
      labs(title='Histogram of unadjusted p-values') +
      xlab('Unadjusted p-values') +
      coord_cartesian(xlim = c(-0.0005, 1.0005)) + 
      theme_minimal()
    
  })
  
  # Histogram of adjusted p-values
  
  output$padjplot <- renderPlot({
    req(analysisResults())
    
    res <- analysisResults()$res
    
    res_df <- as.data.frame(res)
    
    ggplot(res_df[!is.na(res_df$padj), ], aes(x = padj)) +
      geom_histogram(alpha=.5, position='identity', bins = 50) +
      labs(title='Histogram of adjusted p-values') +
      xlab('Adjusted p-values') +
      coord_cartesian(xlim = c(-0.0005, 1.0005)) +
      theme_minimal()
    
  })
  
  
  ####----DE results table----####
  
  # DE results table
  output$deTable <- renderDataTable({
    req(analysisResults())
    res_df <- as.data.frame(analysisResults()$res)
    # Append shrunken LFC and s-value columns if available
    res_shrunk <- analysisResults()$res_shrunk
    if (!is.null(res_shrunk)) {
      shrunk_lfc <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
      res_df$shrunkLFC <- shrunk_lfc[rownames(res_df)]
      if ("svalue" %in% colnames(res_shrunk)) {
        svals <- setNames(res_shrunk$svalue, rownames(res_shrunk))
        res_df$svalue <- svals[rownames(res_df)]
      }
    }
    datatable(res_df, 
              colnames = c("Gene ID" = 1), 
              caption = 'Table of DEGs for the selected contrast',
              class = 'display')
  })
  
  
  
  ####----Heatmap----####
  
  # Update heatmap group choices when analysis results are available
  observeEvent(analysisResults(), {
    req(analysisResults())
    available_groups <- unique(as.character(colData(analysisResults()$dds)$Group))
    updateSelectInput(session, "heatmapGroups",
                      choices = available_groups,
                      selected = available_groups)  # Default: all groups selected
    updateSelectInput(session, "exploreHeatmapGroups",
                      choices = available_groups,
                      selected = available_groups)
  })
  
  # Heatmap plot
  output$heatmapPlot <- renderPlot({
    req(analysisResults())
    
    res <- analysisResults()$res
    # Most-variable heatmap is unsupervised QC -> blind VST;
    # DE-gene heatmap is a downstream plot -> design-aware VST.
    vsd <- if (input$heatmapGeneSource == "variance") {
      analysisResults()$vsd_qc
    } else {
      analysisResults()$vsd
    }
    
    # Get expression data
    mat <- assay(vsd)
    
    # Select genes based on chosen source
    if (input$heatmapGeneSource == "de") {
      # --- Top DE genes (contrast-dependent) ---
      res_df <- as.data.frame(res)
      res_df$abs_lfc <- abs(res_df$log2FoldChange)
      res_df$abs_stat <- abs(res_df$stat)
      
      top_genes <- switch(input$heatmapSortBy,
                          "padj"     = head(rownames(res_df[order(res_df$padj, na.last = TRUE), ]), input$heatmapTopN),
                          "abs_lfc"  = head(rownames(res_df[order(res_df$abs_lfc, decreasing = TRUE, na.last = TRUE), ]), input$heatmapTopN),
                          "abs_stat" = head(rownames(res_df[order(res_df$abs_stat, decreasing = TRUE, na.last = TRUE), ]), input$heatmapTopN)
      )
      
      heatmap_title <- paste("Top", length(top_genes[!is.na(top_genes)]), "DE genes —",
                             switch(input$heatmapSortBy,
                                    "padj"     = "sorted by adjusted p-value",
                                    "abs_lfc"  = "sorted by absolute log2 fold change",
                                    "abs_stat" = "sorted by absolute test statistic"))
      
    } else {
      # --- Most variable genes (contrast-independent) ---
      row_vars <- apply(mat, 1, var)
      row_vars <- sort(row_vars, decreasing = TRUE)
      n_genes  <- min(input$heatmapTopN, length(row_vars))
      top_genes <- names(row_vars)[seq_len(n_genes)]
      
      heatmap_title <- paste("Top", n_genes, "most variable genes (by variance across all samples)")
    }
    
    # Remove any NA gene names
    top_genes <- top_genes[!is.na(top_genes)]
    
    # Subset expression matrix
    heatmap_mat <- mat[top_genes, , drop = FALSE]
    
    # Filter samples by selected groups
    if (!is.null(input$heatmapGroups) && length(input$heatmapGroups) > 0) {
      selected_samples <- colData(vsd)$Group %in% input$heatmapGroups
      heatmap_mat <- heatmap_mat[, selected_samples, drop = FALSE]
      
      # Update sample annotation to match filtered samples
      sample_annotation <- data.frame(
        Group = colData(vsd)$Group[selected_samples],
        row.names = colnames(heatmap_mat)
      )
    } else {
      # If no groups selected, show message
      validate(need(length(input$heatmapGroups) > 0, "Please select at least one group to display."))
    }
    
    # remove zero-variance rows before correlation clustering
    row_vars <- apply(heatmap_mat, 1, var, na.rm = TRUE)
    heatmap_mat <- heatmap_mat[row_vars > 0, , drop = FALSE]
    
    
    # Set up colors
    if (input$heatmapColorScheme %in% c("viridis", "plasma")) {
      colors <- if (input$heatmapColorScheme == "viridis") {
        viridisLite::viridis(100)
      } else {
        viridisLite::plasma(100)
      }
    } else {
      colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, input$heatmapColorScheme)))(100)
      
    }
    
    # Create annotation colors - handle any number of groups
    n_groups <- length(unique(sample_annotation$Group))
    if (n_groups <= 8) {
      group_colors <- RColorBrewer::brewer.pal(max(n_groups, 3), "Set2")[seq_len(n_groups)]
    } else {
      group_colors <- colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(n_groups)
    }
    names(group_colors) <- unique(sample_annotation$Group)
    annotation_colors <- list(Group = group_colors)
    
    validate(need(nrow(heatmap_mat) >= 2 && ncol(heatmap_mat) >= 2,
                  "Need at least 2 genes and 2 samples to draw the heatmap."))
    
    # Generate heatmap
    tryCatch({
      pheatmap::pheatmap(
        heatmap_mat,
        scale = input$heatmapScale,
        clustering_distance_rows = "correlation",
        clustering_distance_cols = "correlation",
        cluster_rows = input$heatmapClusterRows,
        cluster_cols = input$heatmapClusterCols,
        show_rownames = input$heatmapShowRowNames,
        show_colnames = input$heatmapShowColNames,
        annotation_col = sample_annotation,
        annotation_colors = annotation_colors,
        color = colors,
        main = heatmap_title,
        fontsize = 10,
        fontsize_row = if (input$heatmapShowRowNames && length(top_genes) > 50) 6 else 8,
        fontsize_col = if (input$heatmapShowColNames) 8 else 8
      )
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Heatmap error:\n", e$message),
           col = "red", cex = 1.2)
    })
    
  }, res = 96)
  
  
  ####----GSEA----####
  
  gseaResults <- eventReactive(input$runGSEA, {
    withProgress(message = "Running GSEA analysis", value = 0, {
      appendLog("Running GSEA analysis...")
      showNotification("Running GSEA analysis...", type="message")
      incProgress(0.2)
      req(analysisResults())
      ba <- analysisResults()
      
      
      orgdb_name <- isolate(input$organism)
      orgdb <- isolate(get(orgdb_name))
      
      # 1) Choose the ranking metric
      metric_col <- switch(input$gseaMetric,
                           stat = "stat",
                           log2FoldChange = "log2FoldChange",
                           shrunkLFC = "shrunkLFC")
      
      if (metric_col == "shrunkLFC" && !"shrunkLFC" %in% names(ba$res_entrez)) {
        showNotification("Shrunken LFCs not available. Enable 'Apply LFC shrinkage' in the sidebar and re-run analysis.",
                         type = "error", duration = 8)
        return(NULL)
      }
      
      validate(need(metric_col %in% names(ba$res_entrez),
                    sprintf("Column '%s' not found in DE results.", metric_col)))
      
      m <- ba$res_entrez[[metric_col]]
      names(m) <- ba$res_entrez$ENTREZID
      
      # 2) Clean: drop NA/Inf, collapse duplicates (keep max), sort
      ok <- is.finite(m)
      m <- m[ok]
      
      # tapply returns an array; coerce back to a plain named numeric vector
      m <- tapply(m, names(m), max)                  # collapse dup ENTREZ to max
      m <- sort(m, decreasing = TRUE)
      m <- setNames(as.vector(m), names(m))          # <-- ensure class "numeric" w/ names
      
      validate(need(length(m) >= input$gseaMin,
                    "Not enough ranked genes to run GSEA."))
      
      # Run the appropriate gse function — each branch wrapped in tryCatch
      # so the eventReactive ALWAYS returns a value (result or NULL).
      
      gse <- NULL
      
      if (input$gsea_type == "GO") {
        gse <- tryCatch({
          clusterProfiler::gseGO(
            geneList     = m,
            OrgDb        = orgdb,
            keyType      = "ENTREZID",
            ont          = input$gseaOnt,
            minGSSize    = input$gseaMin,
            maxGSSize    = input$gseaMax,
            pvalueCutoff = input$gseaP,
            verbose      = TRUE
          )
        }, error = function(e) {
          showNotification(paste("GO GSEA failed:", e$message),
                           type = "error", duration = NULL)
          NULL
        })
        
      } else if (input$gsea_type == "Wiki Pathways") {
        validate(need(nzchar(input$wikiorg),
                      "Please select an organism for WikiPathways."))
        gse <- tryCatch({
          clusterProfiler::gseWP(
            geneList     = m,
            organism     = input$wikiorg,
            minGSSize    = input$gseaMin,
            maxGSSize    = input$gseaMax,
            pvalueCutoff = input$gseaP,
            verbose      = TRUE
          )
        }, error = function(e) {
          showNotification(paste("WikiPathways GSEA failed:", e$message),
                           type = "error", duration = NULL)
          NULL
        })
        
      } else if (input$gsea_type == "KEGG") {
        gse <- tryCatch({
          clusterProfiler::gseKEGG(
            geneList     = m,
            organism     = input$keggorg,
            keyType      = "ncbi-geneid",
            minGSSize    = input$gseaMin,
            maxGSSize    = input$gseaMax,
            pvalueCutoff = input$gseaP,
            verbose      = TRUE
          )
        }, error = function(e) {
          showNotification(paste("KEGG GSEA failed:", e$message),
                           type = "error", duration = NULL)
          NULL
        })
      }
      
      incProgress(0.8)
      
      if (!is.null(gse)) {
        appendLog("GSEA analysis complete.")
        showNotification("GSEA analysis complete.", type = "message")
      } else {
        appendLog("GSEA analysis failed — see notification for details.")
      }
      
      # Always return gse (possibly NULL) so the reactive has a value
      gse
    })
  })
  
  observeEvent(gseaResults(), {
    gse <- gseaResults()
    if (is.null(gse)) return()
    df <- as.data.frame(gse)
    updateSelectizeInput(
      session, "gseaTerm",
      choices  = df$ID,
      selected = head(df$ID, 1),
      server   = TRUE
    )
  })
  
  output$gseaDotplot <- renderPlot({
    gseres <- gseaResults()
    validate(
      need(!is.null(gseres), "Run GSEA first."),
      need(inherits(gseres, c("gseaResult","enrichResult","compareClusterResult")),
           paste("dotplot() needs a gseaResult/enrichResult. Got:", paste(class(gseres), collapse=", ")))
    )
    enrichplot::dotplot(gseres, showCategory = input$numcategories, color = "NES") +
      ggplot2::scale_fill_gradient2(
        low = "blue3", mid = "white", high = "red3",
        midpoint = 0, name = "NES"
      )  # <- enrichplot
  })
  
  
  
  output$gseaEnrichPlot <- renderPlot({
    gseres <- gseaResults()
    validate(
      need(!is.null(gseres), "No GSEA results to display."),
      need(input$gseaTerm, "Select a term to display.")
    )
    df_check <- as.data.frame(gseres)
    validate(need(input$gseaTerm %in% df_check$ID, "Selected term not found in results."))
    enrichplot::gseaplot2(gseres, geneSetID = input$gseaTerm, title = input$gseaTerm)
  })
  
  output$gseaTable <- DT::renderDataTable({
    gseres <- gseaResults()
    validate(need(!is.null(gseres), "No GSEA results to display."))
    DT::datatable(as.data.frame(gseres),
                  extensions = "Buttons",
                  options = list(dom = "Bfrtip", buttons = c("copy","csv")))
  })
  
  output$dl_gsea <- downloadHandler(
    filename = function() "gsea_results.csv",
    content  = function(f) {
      gse <- gseaResults()
      if (is.null(gse)) return()
      readr::write_csv(as.data.frame(gse), f)
    }
  )
  
  ####----GO----####
  
  goSpeciesCode <- reactive({
    org <- input$organism
    if (org == "org.Hs.eg.db") return("Hs")
    if (org == "org.Mm.eg.db") return("Mm")
    if (org == "org.Rn.eg.db") return("Rn")
    if (org == "org.Dm.eg.db") return("Dm")
    if (org == "org.Dr.eg.db") return("Dr")
    "hsa"
  })
  
  goResults <- eventReactive(input$runGO, {
    withProgress(message = "Running GO analysis", value = 0, {
      appendLog("Running GO analysis...")
      showNotification("Running GO analysis...", type="message")
      incProgress(0.2)
      req(analysisResults())
      ba <- analysisResults()
      
      orgdb_name <- isolate(input$organism)
      orgdb <- isolate(get(orgdb_name))
      
      # First, ensure we have a clean data frame with no length mismatches
      res_clean <- ba$res_entrez[complete.cases(ba$res_entrez[c("padj", "log2FoldChange", "ENTREZID")]), ]
      
      # Direction choice
      direction <- isolate(input$GOdirection)
      padj_thr  <- isolate(input$padjThreshold)
      lfc_thr   <- isolate(input$lfcThreshold)
      
      # Extract vectors
      universe_entrez_ids <- res_clean$ENTREZID
      
      # Fix gene lengths
      gene_lengths <- as.numeric(res_clean$gene_lengths)
      names(gene_lengths) <- res_clean$ENTREZID
      
      # If lengths are unavailable (plain count table), set covariate to NULL
      covariate_arg <- if (all(is.na(gene_lengths))) NULL else gene_lengths
      
      if (is.null(covariate_arg)) {
        appendLog("Note: Gene lengths not available — GO running without length-bias correction.")
        showNotification("GO running without length-bias correction (no gene lengths available).",
                         type = "warning", duration = 6)
      } else {
        appendLog("Gene lengths available — applying length-bias correction in GO.")
      }
      
      # Read species code 
      sp <- isolate(goSpeciesCode())
      
      # Helper to run goana on a gene set
      run_goana <- function(entrez_ids, label) {
        validate(need(length(entrez_ids) >= 2,
                      paste0("Fewer than 2 ", label, " genes with Entrez IDs; cannot run GO.")))
        limma::goana(de = entrez_ids, species = sp,
                     universe = universe_entrez_ids,
                     covariate = covariate_arg)
      }
      
      if (direction == "split") {
        # Run separately on up and down genes
        sig_up   <- res_clean[which(res_clean$padj < padj_thr &
                                      res_clean$log2FoldChange >= lfc_thr), ]
        sig_down <- res_clean[which(res_clean$padj < padj_thr &
                                      res_clean$log2FoldChange <= -lfc_thr), ]
        
        go_up   <- run_goana(sig_up$ENTREZID, "upregulated")
        go_down <- run_goana(sig_down$ENTREZID, "downregulated")
        
        appendLog(sprintf("GO split: %d up genes, %d down genes.",
                          nrow(sig_up), nrow(sig_down)))
        
        result <- list(go_up = go_up, go_down = go_down, direction = "split")
      } else {
        # Filter by chosen direction
        if (direction == "up") {
          sig_genes <- res_clean[which(res_clean$padj < padj_thr &
                                         res_clean$log2FoldChange >= lfc_thr), ]
        } else if (direction == "down") {
          sig_genes <- res_clean[which(res_clean$padj < padj_thr &
                                         res_clean$log2FoldChange <= -lfc_thr), ]
        } else {
          sig_genes <- res_clean[which(res_clean$padj < padj_thr &
                                         abs(res_clean$log2FoldChange) >= lfc_thr), ]
        }
        
        go_results <- run_goana(sig_genes$ENTREZID, direction)
        result <- list(go_results = go_results, direction = direction)
      }
      
      incProgress(0.8)
      appendLog("GO analysis complete.")
      showNotification("GO analysis complete.", type="message")
      
      result
    })
  })
  
  output$GOBarplotUI <- renderUI({
    go_data <- goResults()
    h <- if (!is.null(go_data) && go_data$direction == "split") "900px" else "500px"
    plotOutput("GOBarplot", height = h)
  })
  
  output$GOBarplot <- renderPlot({
    req(goResults(), input$GOontology)
    go_data <- goResults()
    
    if (go_data$direction == "split") {
      # Get top GO for up and down separately
      topgo_up   <- limma::topGO(go_data$go_up,   ontology = input$GOontology, number = input$GOnumber)
      topgo_down <- limma::topGO(go_data$go_down, ontology = input$GOontology, number = input$GOnumber)
      
      topgo_up$Direction   <- "Upregulated"
      topgo_down$Direction <- "Downregulated"
      topgo_up$Term_id     <- rownames(topgo_up)
      topgo_down$Term_id   <- rownames(topgo_down)
      
      combined <- rbind(topgo_up, topgo_down)
      combined$Direction <- factor(combined$Direction, levels = c("Upregulated", "Downregulated"))
      
      ggplot(combined, aes(x = reorder(Term, -log10(P.DE)), y = -log10(P.DE), fill = Direction)) +
        geom_bar(stat = "identity") +
        coord_flip() +
        facet_wrap(~ Direction, ncol = 1, scales = "free_y") +
        scale_fill_manual(values = c("Upregulated" = "#d73027", "Downregulated" = "#4575b4")) +
        theme_minimal(base_size = 13) +
        theme(legend.position = "none",
              strip.text = element_text(face = "bold", size = 13)) +
        labs(x = "GO Terms", y = "-log10(p-value)",
             title = paste("Top GO Terms (split by direction):", input$GOontology))
    } else {
      go_results <- go_data$go_results
      topgo <- limma::topGO(go_results, ontology = input$GOontology, number = input$GOnumber)
      
      dir_label <- switch(go_data$direction,
                          "up"   = " (Upregulated)",
                          "down" = " (Downregulated)",
                          "")
      bar_fill <- switch(go_data$direction,
                         "up"   = "#d73027",
                         "down" = "#4575b4",
                         "grey30")
      
      ggplot(data = topgo, aes(x = reorder(Term, -log10(P.DE)), y = -log10(P.DE))) +
        geom_bar(stat = "identity", fill = bar_fill) +
        coord_flip() +
        theme_minimal(base_size = 13) +
        labs(x = "GO Terms", y = "-log10(p-value)",
             title = paste0("Top GO Terms: ", input$GOontology, dir_label))
    }
  })
  
  output$goTable <- DT::renderDataTable({
    req(goResults(), input$GOontology)
    go_data <- goResults()
    
    if (go_data$direction == "split") {
      topgo_up   <- limma::topGO(go_data$go_up,   ontology = input$GOontology, number = Inf)
      topgo_down <- limma::topGO(go_data$go_down, ontology = input$GOontology, number = Inf)
      topgo_up$GOID       <- rownames(topgo_up)
      topgo_down$GOID     <- rownames(topgo_down)
      topgo_up$Direction   <- "Upregulated"
      topgo_down$Direction <- "Downregulated"
      topgo <- rbind(topgo_up, topgo_down)
      topgo <- topgo[, c("GOID", "Direction", setdiff(names(topgo), c("GOID", "Direction")))]
    } else {
      go_results <- go_data$go_results
      topgo <- limma::topGO(go_results, ontology = input$GOontology, number = Inf)
      topgo$GOID <- rownames(topgo)
      topgo <- topgo[, c("GOID", setdiff(names(topgo), "GOID"))]
    }
    
    DT::datatable(topgo, options = list(pageLength = 10, scrollX = TRUE),
                  rownames = FALSE)
  })
  
  output$dl_go <- downloadHandler(
    filename = function() paste0("GO_", input$GOontology, "_results.csv"),
    content  = function(f) {
      go_data <- goResults()
      
      if (go_data$direction == "split") {
        topgo_up   <- limma::topGO(go_data$go_up,   ontology = input$GOontology, number = Inf)
        topgo_down <- limma::topGO(go_data$go_down, ontology = input$GOontology, number = Inf)
        topgo_up$GOID       <- rownames(topgo_up)
        topgo_down$GOID     <- rownames(topgo_down)
        topgo_up$Direction   <- "Upregulated"
        topgo_down$Direction <- "Downregulated"
        topgo <- rbind(topgo_up, topgo_down)
      } else {
        go_results <- go_data$go_results
        topgo <- limma::topGO(go_results, ontology = input$GOontology, number = Inf)
        topgo$GOID <- rownames(topgo)
      }
      
      readr::write_csv(topgo, f)
    }
  )
  
  # ============================================================
  ####---- EXPLORE GENE SETS – server logic ----####
  # ============================================================
  
  exploreGenes <- reactiveVal(NULL)  # data.frame with at least GeneSymbol column
  exploreTermLabel <- reactiveVal("")
  
  # --- Dynamic term selector ---
  output$exploreTermUI <- renderUI({
    src <- input$exploreSource
    
    if (src == "go") {
      req(goResults())
      go_data <- goResults()
      # Combine results if split mode; otherwise use single result
      if (go_data$direction == "split") {
        go_df <- rbind(go_data$go_up, go_data$go_down)
        go_df <- go_df[!duplicated(rownames(go_df)), ]
      } else {
        go_df <- go_data$go_results
      }
      # Show top terms across all ontologies, ordered by P.DE
      go_df <- go_df[order(go_df$P.DE), ]
      term_choices <- setNames(rownames(go_df),
                               paste0(rownames(go_df), ": ", go_df$Term, " (p=", signif(go_df$P.DE, 3), ")"))
      #term_choices <- head(term_choices, 200) # commented out so that all terms are available (slower)
      selectizeInput("exploreTerm", "Select GO term:", choices = term_choices, selected = term_choices[1])
      
    } else if (src == "gsea") {
      req(gseaResults())
      gsea_df <- as.data.frame(gseaResults())
      term_choices <- setNames(gsea_df$ID,
                               paste0(gsea_df$ID, ": ", gsea_df$Description, " (p.adj=", signif(gsea_df$p.adjust, 3), ")"))
      selectizeInput("exploreTerm", "Select GSEA term:", choices = term_choices, selected = term_choices[1])
      
    } else if (src == "kegg") {
      req(gageRes())
      gr <- gageRes()
      up_ids   <- if (NROW(gr$up))   gr$up$PathwayID   else character(0)
      down_ids <- if (NROW(gr$down)) gr$down$PathwayID else character(0)
      up_desc   <- if (NROW(gr$up))   gr$up$Description   else character(0)
      down_desc <- if (NROW(gr$down)) gr$down$Description else character(0)
      
      all_ids   <- c(up_ids, down_ids)
      all_descs <- c(up_desc, down_desc)
      if (length(all_ids) == 0) return(helpText("No significant KEGG pathways found. Run GAGE first."))
      
      term_choices <- setNames(all_ids, paste0(all_ids, ": ", all_descs))
      selectizeInput("exploreTerm", "Select KEGG pathway:", choices = term_choices, selected = term_choices[1])
    }
  })
  
  # --- Load genes for the selected term ---
  observeEvent(input$loadTermGenesBtn, {
    req(input$exploreTerm, analysisResults())
    
    src <- input$exploreSource
    term_id <- input$exploreTerm
    orgdb_name <- isolate(input$organism)
    orgdb <- get(orgdb_name)
    ba <- analysisResults()
    res_df <- as.data.frame(ba$res)
    res_df$GeneSymbol <- rownames(res_df)
    res_entrez <- ba$res_entrez
    
    gene_symbols <- character(0)
    
    withProgress(message = "Looking up genes in term...", value = 0.3, {
      
      if (src == "go") {
        # Get ENTREZID for this GO term from the OrgDb
        tryCatch({
          entrez_in_term <- AnnotationDbi::select(orgdb, keys = term_id,
                                                  columns = "ENTREZID",
                                                  keytype = "GOALL")$ENTREZID
          entrez_in_term <- unique(entrez_in_term[!is.na(entrez_in_term)])
          
          # Map to gene symbols via res_entrez
          matched <- res_entrez[res_entrez$ENTREZID %in% entrez_in_term, ]
          gene_symbols <- unique(matched$GeneIDs)
          
          # Store the term label
          go_data <- goResults()
          if (go_data$direction == "split") {
            go_df <- rbind(go_data$go_up, go_data$go_down)
            go_df <- go_df[!duplicated(rownames(go_df)), ]
          } else {
            go_df <- go_data$go_results
          }
          if (term_id %in% rownames(go_df)) {
            exploreTermLabel(paste0(term_id, ": ", go_df[term_id, "Term"]))
          } else {
            exploreTermLabel(term_id)
          }
        }, error = function(e) {
          showNotification(paste("GO lookup failed:", conditionMessage(e)), type = "error")
        })
        
      } else if (src == "gsea") {
        gsea_df <- as.data.frame(gseaResults())
        row <- gsea_df[gsea_df$ID == term_id, ]
        if (nrow(row) == 0) {
          showNotification("Term not found in GSEA results.", type = "error")
          return()
        }
        # core_enrichment contains slash-separated ENTREZID
        core_entrez <- unlist(strsplit(row$core_enrichment, "/"))
        matched <- res_entrez[res_entrez$ENTREZID %in% core_entrez, ]
        gene_symbols <- unique(matched$GeneIDs)
        exploreTermLabel(paste0(term_id, ": ", row$Description))
        
      } else if (src == "kegg") {
        gr <- gageRes()
        sp <- gr$species
        
        tryCatch({
          kegg_entrez <- character(0)
          
          # Use the same kegg.gsets that GAGE used — guaranteed Entrez IDs
          kg <- gage::kegg.gsets(species = sp, id.type = "entrez", check.new = FALSE)
          matching_idx <- grep(paste0("^", term_id), names(kg$kg.sets))
          
          if (length(matching_idx) > 0) {
            kegg_entrez <- unique(kg$kg.sets[[matching_idx[1]]])
          }
          
          kegg_entrez <- kegg_entrez[!is.na(kegg_entrez) & nzchar(kegg_entrez)]
          
          # Force both to character for safe matching
          kegg_entrez_chr <- as.character(kegg_entrez)
          entrez_col_chr  <- as.character(res_entrez$ENTREZID)
          
          matched <- res_entrez[entrez_col_chr %in% kegg_entrez_chr, ]
          gene_symbols <- unique(matched$GeneIDs)
          
          # Label
          all_paths <- rbind(
            if (NROW(gr$up)) gr$up else NULL,
            if (NROW(gr$down)) gr$down else NULL
          )
          desc_row <- all_paths[all_paths$PathwayID == term_id, ]
          if (NROW(desc_row) > 0) {
            exploreTermLabel(paste0(term_id, ": ", desc_row$Description[1]))
          } else {
            exploreTermLabel(term_id)
          }
        }, error = function(e) {
          showNotification(paste("KEGG lookup failed:", conditionMessage(e)), type = "error")
        })
      }
      
      incProgress(0.7)
    })
    
    # Filter to genes that exist in the DESeq2 results
    gene_symbols <- gene_symbols[gene_symbols %in% rownames(res_df)]
    
    if (length(gene_symbols) == 0) {
      showNotification("No genes from this term found in the DE results.", type = "warning")
      exploreGenes(NULL)
      return()
    }
    
    # Build output table — select only columns that actually exist in res_df
    # (stat is dropped by ashr shrinkage; shrunkLFC only exists when shrinkage was applied).
    want_cols <- intersect(
      c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "shrunkLFC"),
      names(res_df)
    )
    out_df <- res_df[gene_symbols, want_cols, drop = FALSE]
    out_df$GeneSymbol <- rownames(out_df)
    out_df <- out_df[, c("GeneSymbol", setdiff(names(out_df), "GeneSymbol"))]
    out_df <- out_df[order(out_df$padj), ]
    rownames(out_df) <- NULL
    
    exploreGenes(out_df)
    showNotification(paste(nrow(out_df), "genes loaded from", exploreTermLabel()), type = "message")
  })
  
  output$exploreGeneCountMsg <- renderUI({
    eg <- exploreGenes()
    if (is.null(eg)) return(NULL)
    tags$p(style = "font-weight:bold;",
           paste0(nrow(eg), " genes in: ", exploreTermLabel()))
  })
  
  # --- Gene table ---
  output$exploreGeneTable <- DT::renderDataTable({
    req(exploreGenes())
    DT::datatable(exploreGenes(), options = list(pageLength = 15, scrollX = TRUE), rownames = FALSE)
  })
  
  output$dl_explore_genes <- downloadHandler(
    filename = function() paste0("geneset_", gsub("[^A-Za-z0-9]", "_", exploreTermLabel()), ".csv"),
    content  = function(f) readr::write_csv(req(exploreGenes()), f)
  )
  
  # --- Heatmap ---
  output$exploreHeatmap <- renderPlot({
    req(exploreGenes(), analysisResults())
    
    genes <- exploreGenes()$GeneSymbol
    vsd   <- analysisResults()$vsd
    mat   <- assay(vsd)
    
    genes_in_mat <- genes[genes %in% rownames(mat)]
    validate(need(length(genes_in_mat) >= 2, "Need at least 2 genes to draw a heatmap."))
    
    hm_mat <- mat[genes_in_mat, , drop = FALSE]
    
    # Filter samples by selected groups
    validate(need(length(input$exploreHeatmapGroups) > 0,
                  "Please select at least one group to display."))
    selected_samples <- colData(vsd)$Group %in% input$exploreHeatmapGroups
    hm_mat <- hm_mat[, selected_samples, drop = FALSE]
    validate(need(ncol(hm_mat) >= 2,
                  "Need at least 2 samples after group filtering."))
    
    # Annotation
    sample_annotation <- data.frame(
      Group = colData(vsd)$Group[selected_samples],
      row.names = colnames(hm_mat)
    )
    
    n_groups <- length(unique(sample_annotation$Group))
    if (n_groups <= 8) {
      group_colors <- RColorBrewer::brewer.pal(max(n_groups, 3), "Set2")[seq_len(n_groups)]
    } else {
      group_colors <- colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(n_groups)
    }
    names(group_colors) <- unique(sample_annotation$Group)
    
    # Colors
    if (input$exploreHeatColor == "viridis") {
      colors <- viridisLite::viridis(100)
    } else {
      colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, input$exploreHeatColor)))(100)
    }
    
    # Draw heatmap
    tryCatch({
      pheatmap::pheatmap(
        hm_mat,
        scale = input$exploreHeatScale,
        clustering_distance_rows = "correlation",
        clustering_distance_cols = "correlation",
        show_rownames = (length(genes_in_mat) <= 80),
        annotation_col = sample_annotation,
        annotation_colors = list(Group = group_colors),
        color = colors,
        main = exploreTermLabel(),
        fontsize = 10,
        fontsize_row = if (length(genes_in_mat) > 50) 6 else 8
      )
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Heatmap error:\n", e$message),
           col = "red", cex = 1.2)
    })
    
  }, res = 96)
  
  #### ---- Boxplots ---- ####
  output$exploreBoxplotGeneUI <- renderUI({
    req(exploreGenes())
    genes <- exploreGenes()$GeneSymbol
    selectizeInput("exploreBoxGene", "Select gene(s) to plot:",
                   choices = genes, selected = head(genes, min(6, length(genes))),
                   multiple = TRUE,
                   options = list(maxItems = 20))
  })
  
  output$exploreBoxplot <- renderPlot({
    req(input$exploreBoxGene, analysisResults())
    
    vsd <- analysisResults()$vsd
    mat <- assay(vsd)
    meta <- as.data.frame(colData(vsd))
    
    genes_to_plot <- input$exploreBoxGene
    genes_to_plot <- genes_to_plot[genes_to_plot %in% rownames(mat)]
    validate(need(length(genes_to_plot) >= 1, "Select at least one gene."))
    
    # Build long-form data frame
    plot_list <- lapply(genes_to_plot, function(g) {
      data.frame(
        Gene = g,
        Expression = mat[g, ],
        Sample = colnames(mat),
        Group = meta$Group,
        stringsAsFactors = FALSE
      )
    })
    plot_df <- do.call(rbind, plot_list)
    
    ggplot(plot_df, aes(x = Group, y = Expression)) +
      geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.5) +
      geom_jitter(aes(colour = Group), width = 0.2, size = 2) +
      facet_wrap(~ Gene, scales = "free_y") +
      theme_minimal(base_size = 13) +
      labs(title = exploreTermLabel(),
           y = "VST-normalised expression", x = "Group") +
      theme(legend.position = "bottom")
  })
  
  ##### ---- Volcano with highlighted genes ---- #####
  output$exploreVolcano <- renderPlot({
    req(exploreGenes(), analysisResults())
    
    res <- analysisResults()$res
    res_df <- as.data.frame(res)
    res_df$GeneSymbol <- rownames(res_df)
    
    # Optionally swap x-axis to shrunken LFC
    use_shrunk <- isTRUE(input$exploreVolcUseShrunk)
    res_shrunk <- analysisResults()$res_shrunk
    if (use_shrunk && !is.null(res_shrunk)) {
      shrunk_lfc <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
      res_df$plot_lfc <- shrunk_lfc[rownames(res_df)]
    } else {
      res_df$plot_lfc <- res_df$log2FoldChange
      if (use_shrunk && is.null(res_shrunk)) {
        showNotification("Shrunken LFCs not available. Enable 'Apply LFC shrinkage' and re-run. Showing unshrunk LFCs.",
                         type = "warning", duration = 6)
      }
    }
    
    term_genes <- exploreGenes()$GeneSymbol
    res_df$InTerm <- res_df$GeneSymbol %in% term_genes
    
    # Significance for colouring the term genes (always uses original LFC)
    lfc_cutoff  <- input$lfcThreshold
    padj_cutoff <- input$padjThreshold
    
    res_df$TermStatus <- "Background"
    res_df$TermStatus[res_df$InTerm & !is.na(res_df$padj) & res_df$padj < padj_cutoff & res_df$log2FoldChange >= lfc_cutoff]  <- "In term (Up)"
    res_df$TermStatus[res_df$InTerm & !is.na(res_df$padj) & res_df$padj < padj_cutoff & res_df$log2FoldChange <= -lfc_cutoff] <- "In term (Down)"
    res_df$TermStatus[res_df$InTerm & res_df$TermStatus == "Background"] <- "In term (NS)"
    
    res_df$TermStatus <- factor(res_df$TermStatus,
                                levels = c("Background", "In term (NS)", "In term (Up)", "In term (Down)"))
    
    # Labels for term genes (top by padj)
    term_df <- res_df[res_df$InTerm, ]
    term_df <- term_df[order(term_df$padj), ]
    top_labels <- head(term_df$GeneSymbol, 30)
    res_df$label <- ifelse(res_df$GeneSymbol %in% top_labels, res_df$GeneSymbol, "")
    
    # Alpha: background dim, term genes full
    res_df$pt_alpha <- ifelse(res_df$InTerm, 1, input$exploreVolcAlpha)
    
    # Size: term genes slightly larger
    res_df$pt_size <- ifelse(res_df$InTerm, input$exploreVolcPtSize * 1.5, input$exploreVolcPtSize)
    
    term_colors <- c(
      "Background"     = "grey80",
      "In term (NS)"   = "#f4a736",
      "In term (Up)"   = "#d62728",
      "In term (Down)"  = "#1f77b4"
    )
    
    x_lab <- if (use_shrunk && !is.null(res_shrunk)) "Shrunken log2 Fold Change" else "log2 Fold Change"
    
    # Y-axis metric: padj or s-value
    explore_y <- input$exploreVolcYaxis
    use_svalue_exp <- FALSE
    if (explore_y == "svalue") {
      if (!is.null(res_shrunk) && "svalue" %in% colnames(res_shrunk)) {
        svals <- setNames(res_shrunk$svalue, rownames(res_shrunk))
        res_df$svalue <- svals[rownames(res_df)]
        res_df$plot_y <- -log10(res_df$svalue)
        res_df$plot_y[is.infinite(res_df$plot_y)] <- NA
        use_svalue_exp <- TRUE
        y_lab_exp <- "-log10(s-value)"
      } else {
        showNotification("s-values not available. Run analysis with ashr shrinkage. Falling back to adjusted p-value.",
                         type = "warning", duration = 6)
        res_df$plot_y <- -log10(res_df$padj)
        y_lab_exp <- "-log10(adjusted p-value)"
      }
    } else {
      res_df$plot_y <- -log10(res_df$padj)
      y_lab_exp <- "-log10(adjusted p-value)"
    }
    
    # Plot background first, then term genes on top
    ggplot(res_df, aes(x = plot_lfc, y = plot_y)) +
      geom_point(data = res_df[!res_df$InTerm, ],
                 colour = "grey80", size = input$exploreVolcPtSize,
                 alpha = input$exploreVolcAlpha) +
      geom_point(data = res_df[res_df$InTerm, ],
                 aes(colour = TermStatus),
                 size = input$exploreVolcPtSize * 1.5, alpha = 1) +
      ggrepel::geom_text_repel(
        data = res_df[res_df$label != "", ],
        aes(label = label),
        size = input$exploreVolcLabelSize,
        max.overlaps = 25, show.legend = FALSE,
        segment.size = 0.3, segment.color = "grey40"
      ) +
      scale_colour_manual(values = term_colors, name = "Gene status") +
      geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", colour = "grey40") +
      theme_minimal(base_size = 13) +
      labs(title = exploreTermLabel(),
           x = x_lab, y = y_lab_exp)
  }, res = 96)
  
  ####----Interactive volcano plot output----####
  
  output$volcanoPlot <- renderPlotly({
    req(analysisResults())
    
    res <- analysisResults()$res
    res_df <- as.data.frame(res)
    
    # Optionally swap x-axis to shrunken LFC
    use_shrunk <- isTRUE(input$volcUseShrunk)
    res_shrunk <- analysisResults()$res_shrunk
    if (use_shrunk && !is.null(res_shrunk)) {
      shrunk_lfc <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
      res_df$plot_lfc <- shrunk_lfc[rownames(res_df)]
    } else {
      res_df$plot_lfc <- res_df$log2FoldChange
    }
    
    res_df$log10padj <- -log10(res_df$padj)
    res_df$log10padj[is.infinite(res_df$log10padj)] <- NA
    
    # Y-axis metric: padj or s-value
    ivolc_y <- input$iVolcYaxis
    use_svalue <- FALSE
    if (ivolc_y == "svalue") {
      if (!is.null(res_shrunk) && "svalue" %in% colnames(res_shrunk)) {
        svals <- setNames(res_shrunk$svalue, rownames(res_shrunk))
        res_df$svalue <- svals[rownames(res_df)]
        res_df$log10sv <- -log10(res_df$svalue)
        res_df$log10sv[is.infinite(res_df$log10sv)] <- NA
        use_svalue <- TRUE
      } else {
        showNotification("s-values not available. Run analysis with ashr shrinkage. Falling back to adjusted p-value.",
                         type = "warning", duration = 6)
      }
    }
    y_col_i <- if (use_svalue) "log10sv" else "log10padj"
    y_lab_i <- if (use_svalue) "-log10 s-value" else "-log10 Adjusted p-value"
    
    # Thresholding
    lfc_cutoff <- input$lfcThreshold
    padj_cutoff <- input$padjThreshold
    
    # Significance — always based on padj
    res_df$significance <- "Not significant"
    res_df$significance[res_df$padj < padj_cutoff & res_df$log2FoldChange >= lfc_cutoff] <- "Upregulated"
    res_df$significance[res_df$padj < padj_cutoff & res_df$log2FoldChange <= -lfc_cutoff] <- "Downregulated"
    
    # Set levels so even missing categories are recognized
    res_df$significance <- factor(res_df$significance,
                                  levels = c("Downregulated", "Not significant", "Upregulated"))
    
    volcano_colors <- c(
      "Downregulated" = "blue",
      "Not significant" = "grey",
      "Upregulated" = "red"
    )
    
    volcano_data <- res_df
    volcano_data$Gene <- rownames(volcano_data)
    
    x_lab <- if (use_shrunk && !is.null(res_shrunk)) "Shrunken log2 Fold Change" else "log2 Fold Change"
    
    p <- plotly::plot_ly(
      data = volcano_data,
      x = ~plot_lfc,
      y = as.formula(paste0("~", y_col_i)),
      type = "scatter",
      mode = "markers",
      text = ~paste("Gene: ", Gene, "<br>Log2FC: ", signif(log2FoldChange, 3),
                    if (use_shrunk && !is.null(res_shrunk)) paste0("<br>Shrunk Log2FC: ", signif(plot_lfc, 3)) else "",
                    "<br>padj: ", signif(padj, 4),
                    if (use_svalue) paste0("<br>s-value: ", signif(svalue, 4)) else ""),
      color = ~significance,
      colors = volcano_colors,
      key = ~Gene,
      source = "volcano",
      marker = list(size = 4)
    )
    
    p <- plotly::event_register(p, "plotly_click")
    
    y_max <- max(volcano_data[[y_col_i]], na.rm = TRUE)
    
    plotly::layout(
      p,
      title = "Interactive Volcano Plot",
      xaxis = list(title = x_lab),
      yaxis = list(title = y_lab_i),
      shapes = list(
        list(type = "line", x0 = -lfc_cutoff, x1 = -lfc_cutoff, y0 = 0, y1 = y_max, line = list(dash = "dash")),
        list(type = "line", x0 =  lfc_cutoff, x1 =  lfc_cutoff, y0 = 0, y1 = y_max, line = list(dash = "dash")),
        list(type = "line", y0 = -log10(padj_cutoff), y1 = -log10(padj_cutoff),
             x0 = min(volcano_data$plot_lfc, na.rm = TRUE), x1 = max(volcano_data$plot_lfc, na.rm = TRUE), line = list(dash = "dash"))
      )
    )
    
  })
  
  
  output$geneBoxplot <- renderPlot({
    click <- plotly::event_data("plotly_click", source = "volcano")
    
    req(click$key)
    clicked_gene <- click$key
    
    res <- analysisResults()$res
    vst_mat <- assay(analysisResults()$vsd)
    sample_meta <- as.data.frame(colData(analysisResults()$dds))
    
    
    df <- data.frame(
      Expression = vst_mat[clicked_gene, ],
      Sample = colnames(vst_mat),
      Group = sample_meta$Group
    )
    
    ggplot(df, aes(x = Group, y = Expression)) +
      geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.5) +
      geom_jitter(aes(color = Group), width = 0.2, size = 2) +
      theme_minimal() +
      labs(
        title = paste("Expression of", clicked_gene),
        y = "vst-normalized expression",
        x = "Group"
      )
  })
  
  ####----Normal volcano plot----####
  output$standardvolcanoplot <- renderPlot({
    req(analysisResults())
    
    res <- analysisResults()$res
    res_df <- as.data.frame(res)
    
    # Optionally swap x-axis to shrunken LFC
    use_shrunk <- isTRUE(input$volcUseShrunk)
    res_shrunk <- analysisResults()$res_shrunk
    if (use_shrunk && !is.null(res_shrunk)) {
      shrunk_lfc <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
      res_df$plot_lfc <- shrunk_lfc[rownames(res_df)]
    } else {
      res_df$plot_lfc <- res_df$log2FoldChange
      if (use_shrunk && is.null(res_shrunk)) {
        showNotification("Shrunken LFCs not available. Enable 'Apply LFC shrinkage' and re-run. Showing unshrunk LFCs.",
                         type = "warning", duration = 6)
      }
    }
    
    # Basic sanity checks (DESeq2 results should have these)
    validate(
      need("log2FoldChange" %in% names(res_df), "Missing log2FoldChange in results."),
      need("padj" %in% names(res_df), "Missing padj in results."),
      need("pvalue" %in% names(res_df), "Missing pvalue in results.")
    )
    
    # Compute -log10 metrics, handling padj/pvalue == 0
    # Only genes with literal zero p-values are "capped" (their displayed value is
    # a substitute). Genuinely very significant genes are plotted at their real values.
    padj_was_zero <- !is.na(res_df$padj) & res_df$padj == 0
    p_was_zero    <- !is.na(res_df$pvalue) & res_df$pvalue == 0
    
    min_nonzero_padj <- min(res_df$padj[res_df$padj > 0], na.rm = TRUE)
    min_nonzero_p    <- min(res_df$pvalue[res_df$pvalue > 0], na.rm = TRUE)
    
    res_df$log10padj <- -log10(ifelse(padj_was_zero, min_nonzero_padj, res_df$padj))
    res_df$log10p    <- -log10(ifelse(p_was_zero, min_nonzero_p, res_df$pvalue))
    
    # s-values from ashr shrinkage (if available)
    y_choice <- input$volcYaxis
    if (y_choice == "svalue") {
      if (!is.null(res_shrunk) && "svalue" %in% colnames(res_shrunk)) {
        svals <- setNames(res_shrunk$svalue, rownames(res_shrunk))
        res_df$svalue <- svals[rownames(res_df)]
        sv_was_zero <- !is.na(res_df$svalue) & res_df$svalue == 0
        min_nonzero_sv <- min(res_df$svalue[res_df$svalue > 0], na.rm = TRUE)
        res_df$log10sv <- -log10(ifelse(sv_was_zero, min_nonzero_sv, res_df$svalue))
        res_df$capped <- sv_was_zero
        p_col <- "svalue"; y_col <- "log10sv"; y_lab <- "-Log10 s-value"
      } else {
        showNotification("s-values not available. Run analysis with ashr shrinkage enabled. Falling back to adjusted p-value.",
                         type = "warning", duration = 6)
        y_choice <- "padj"
      }
    }
    if (y_choice == "padj") {
      res_df$capped <- padj_was_zero
      p_col <- "padj"; y_col <- "log10padj"; y_lab <- "-Log10 Adjusted P-value"
    } else if (y_choice == "pvalue") {
      res_df$capped <- p_was_zero
      p_col <- "pvalue"; y_col <- "log10p"; y_lab <- "-Log10 P-value"
    }
    
    # Thresholds
    lfc_cutoff <- input$lfcThreshold
    p_cutoff   <- input$padjThreshold
    
    # Significance — always based on original padj regardless of y-axis choice
    res_df$significance <- "Not significant"
    sig_ok <- !is.na(res_df$padj) & (res_df$padj < p_cutoff)
    
    res_df$significance[sig_ok & res_df$log2FoldChange >=  lfc_cutoff] <- "Upregulated"
    res_df$significance[sig_ok & res_df$log2FoldChange <= -lfc_cutoff] <- "Downregulated"
    
    res_df$significance <- factor(
      res_df$significance,
      levels = c("Downregulated", "Not significant", "Upregulated")
    )
    
    # Label top genes by chosen p metric (and avoid NA ordering issues)
    n_top <- input$topgenes
    
    res_filt <- res_df %>%
      filter(significance %in% c("Upregulated", "Downregulated"))
    
    ord <- order(res_filt[[p_col]], na.last = NA) # removes NA p-values from ranking
    
    top_genes <- rownames(res_filt)[head(ord, n_top)]
    res_df$label <- ifelse(rownames(res_df) %in% top_genes, rownames(res_df), NA)
    
    volcano_colors <- c(
      "Downregulated"   = "blue",
      "Not significant" = "grey",
      "Upregulated"     = "red"
    )
    
    x_lab <- if (use_shrunk && !is.null(res_shrunk)) "Shrunken Log2 Fold Change" else "Log2 Fold Change"
    
    ggplot(res_df, aes(x = plot_lfc, y = .data[[y_col]])) +
      {if (any(res_df$capped, na.rm = TRUE))
        list(
          geom_point(aes(color = significance, shape = capped), size = input$volcpointsize),
          scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                             labels = c("FALSE" = "Within range", "TRUE" = "Capped (p = 0)"),
                             guide = guide_legend(title = NULL))
        )
        else
          geom_point(aes(color = significance), size = input$volcpointsize)
      } +
      scale_color_manual(values = volcano_colors) +
      theme_minimal() +
      theme(
        legend.title = element_text(face = "bold", size = input$volclegendtitlesize),
        legend.text  = element_text(size = input$volclegendtextsize),
        axis.text    = element_text(face = "bold", size = input$volcaxistextsize),
        axis.title   = element_text(face = "bold", size = input$volcaxistitlesize)
      ) +
      labs(
        title = "Volcano Plot",
        x = x_lab,
        y = y_lab
      ) +
      geom_hline(
        yintercept = -log10(p_cutoff),
        linetype = "dashed",
        color = "black"
      ) +
      geom_vline(
        xintercept = c(-lfc_cutoff, lfc_cutoff),
        linetype = "dashed",
        color = "black"
      ) +
      ggrepel::geom_text_repel(
        aes(label = label),
        size = input$volclabelsize,
        max.overlaps = 10
      )
  }, res = 96)
  
  output$dl_res <- downloadHandler(
    filename = function() "deseq2_results.csv",
    content  = function(f) {
      res_df <- as.data.frame(analysisResults()$res)
      res_shrunk <- analysisResults()$res_shrunk
      if (!is.null(res_shrunk)) {
        shrunk_lfc <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
        res_df$shrunkLFC <- shrunk_lfc[rownames(res_df)]
        if ("svalue" %in% colnames(res_shrunk)) {
          svals <- setNames(res_shrunk$svalue, rownames(res_shrunk))
          res_df$svalue <- svals[rownames(res_df)]
        }
      }
      utils::write.csv(res_df, f, row.names = TRUE)
    }
  )
  
  ####----GAGE----####
  
  gageSpeciesCode <- reactive({
    org <- isolate(input$organism)
    if (org == "org.Hs.eg.db") return("hsa")
    if (org == "org.Mm.eg.db") return("mmu")
    if (org == "org.Rn.eg.db") return("rno")
    if (org == "org.Dm.eg.db") return("dme")
    if (org == "org.Dr.eg.db") return("dre")
    "hsa"
  })
  
  gageRes     <- reactiveVal(NULL)
  gageRunning <- reactiveVal(FALSE)
  
  # SINGLE handler for the button
  observeEvent(input$runGAGE, ignoreInit = TRUE, {
    if (isTRUE(gageRunning())) return(invisible(NULL))
    gageRunning(TRUE); on.exit(gageRunning(FALSE), add = TRUE)
    
    withProgress(message = "Running GAGE (KEGG)", value = 0, {
      incProgress(0.05)
      appendLog(sprintf("runGAGE value: %s", isolate(input$runGAGE)))
      appendLog("Running GAGE (KEGG)...")
      
      # Read all inputs once
      sp      <- isolate(gageSpeciesCode())
      min_sz  <- isolate(input$gageMin)
      max_sz  <- isolate(input$gageMax)
      sameDir <- isTRUE(isolate(input$gageSameDir))
      qcut    <- isolate(input$gageP)
      metric  <- isolate(input$gageMetric)
      
      # Build ENTREZ-named vector from DE results
      ba <- isolate(analysisResults())
      req(!is.null(ba), "Run the DE analysis first.")
      req("ENTREZID" %in% names(ba$res_entrez), "ENTREZID not found in DE results.")
      
      metric_col <- if (metric %in% names(ba$res_entrez)) metric else "log2FoldChange"
      if (metric == "shrunkLFC" && !"shrunkLFC" %in% names(ba$res_entrez)) {
        showNotification("Shrunken LFCs not available. Enable 'Apply LFC shrinkage' in the sidebar and re-run analysis.",
                         type = "error", duration = 8)
        return()
      }
      v   <- ba$res_entrez[[metric_col]]
      ids <- as.character(ba$res_entrez[["ENTREZID"]])
      keep <- is.finite(v) & !is.na(ids) & nzchar(ids)
      v <- v[keep]; ids <- ids[keep]
      
      agg <- tapply(v, ids, function(z) z[which.max(abs(z))])
      fc  <- as.numeric(agg); names(fc) <- as.character(names(agg))
      
      # Drop NA/empty names and enforce uniqueness
      ok_names <- !is.na(names(fc)) & nzchar(names(fc))
      fc <- fc[ok_names]
      fc <- fc[!duplicated(names(fc))]
      
      appendLog(sprintf("fc length (unique ENTREZ, cleaned): %d", length(fc)))
      
      # KEGG sets (all pathways), size filter
      gs <- gage::kegg.gsets(species = sp, id.type = "entrez", check.new = FALSE)
      kegg.gs <- lapply(gs$kg.sets, unique)
      kegg.gs <- kegg.gs[vapply(kegg.gs, function(g) length(g) >= min_sz && length(g) <= max_sz, logical(1))]
      
      universe <- unique(unlist(kegg.gs, use.names = FALSE))
      ov <- length(intersect(names(fc), universe))
      appendLog(sprintf("KEGG universe: %d genes; overlap with fc: %d", length(universe), ov))
      
      incProgress(0.5)
      
      # Run GAGE
      gr <- gage::gage(fc, gsets = kegg.gs, same.dir = sameDir, set.size = c(min_sz, max_sz))
      
      # Post-process like your script
      sig_up   <- as.data.frame(gr$greater, stringsAsFactors = FALSE)
      sig_down <- as.data.frame(gr$less,    stringsAsFactors = FALSE)
      
      # filter (prefer q.val; fallback p.val); don't drop rows for other NA columns
      if ("q.val" %in% names(sig_up))   sig_up   <- sig_up[!is.na(sig_up$q.val)   & sig_up$q.val   <= qcut, , drop = FALSE]
      else if ("p.val" %in% names(sig_up))   sig_up   <- sig_up[!is.na(sig_up$p.val)   & sig_up$p.val   <= qcut, , drop = FALSE]
      
      if ("q.val" %in% names(sig_down)) sig_down <- sig_down[!is.na(sig_down$q.val) & sig_down$q.val <= qcut, , drop = FALSE]
      else if ("p.val" %in% names(sig_down)) sig_down <- sig_down[!is.na(sig_down$p.val) & sig_down$p.val <= qcut, , drop = FALSE]
      
      # Add KEGG ID column (first 8 chars of rownames)
      rn_up   <- rownames(sig_up);   sig_up$PathwayID   <- if (!is.null(rn_up))   substr(rn_up,   1, 8) else character(0)
      rn_down <- rownames(sig_down); sig_down$PathwayID <- if (!is.null(rn_down)) substr(rn_down, 1, 8) else character(0)
      sig_up$Direction   <- if (nrow(sig_up))   rep("Up",   nrow(sig_up))   else character(0)
      sig_down$Direction <- if (nrow(sig_down)) rep("Down", nrow(sig_down)) else character(0)
      
      # human-readable pathway name at the end of the row
      sig_up$Description   <- if (!is.null(rn_up))   trimws(sub("^\\S+\\s*", "", rn_up))   else character(0)
      sig_down$Description <- if (!is.null(rn_down)) trimws(sub("^\\S+\\s*", "", rn_down)) else character(0)
      
      # Order for display
      if ("q.val" %in% names(sig_up))   sig_up   <- sig_up[order(sig_up$q.val),   , drop = FALSE]
      if ("q.val" %in% names(sig_down)) sig_down <- sig_down[order(sig_down$q.val), , drop = FALSE]
      if (!"q.val" %in% names(sig_up)   && "p.val" %in% names(sig_up))   sig_up   <- sig_up[order(sig_up$p.val),   , drop = FALSE]
      if (!"q.val" %in% names(sig_down) && "p.val" %in% names(sig_down)) sig_down <- sig_down[order(sig_down$p.val), , drop = FALSE]
      
      appendLog(sprintf("GAGE significant: up=%d, down=%d (cutoff=%.3f)", nrow(sig_up), nrow(sig_down), qcut))
      
      # Publish results ONCE for the rest of the app
      gageRes(list(up = sig_up, down = sig_down, fc = fc, species = sp))
      
      incProgress(0.98)
      showNotification("GAGE analysis complete.", type = "message")
      appendLog("GAGE analysis complete.")
    })
  })
  
  # ---- Tables ----
  output$gageUpTable <- DT::renderDataTable({
    gr <- req(gageRes()); df <- gr$up
    if (!NROW(df)) return(DT::datatable(data.frame(Message = "No significant upregulated pathways."),
                                        options = list(dom = 't'), rownames = FALSE))
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    rownames(df) <- NULL
    # ensure PathwayID present (you already add it upstream)
    if (!"PathwayID" %in% names(df)) {
      rn <- gr$up |> rownames()
      df$PathwayID <- if (!is.null(rn)) substr(rn, 1, 8) else ""
    }
    # ensure Description present (you added upstream)
    if (!"Description" %in% names(df)) {
      rn <- gr$up |> rownames()
      df$Description <- if (!is.null(rn)) trimws(sub("^\\S+\\s*", "", rn)) else ""
    }
    # (Optional) keep Description as the last column
    last_cols <- c(setdiff(names(df), "Description"), "Description")
    df <- df[, last_cols, drop = FALSE]
    
    DT::datatable(df, options = list(pageLength = 10), selection = "single", rownames = FALSE)
  })
  
  output$gageDownTable <- DT::renderDataTable({
    gr <- req(gageRes()); df <- gr$down
    if (!NROW(df)) return(DT::datatable(data.frame(Message = "No significant downregulated pathways."),
                                        options = list(dom = 't'), rownames = FALSE))
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    rownames(df) <- NULL
    if (!"PathwayID" %in% names(df)) {
      rn <- gr$down |> rownames()
      df$PathwayID <- if (!is.null(rn)) substr(rn, 1, 8) else ""
    }
    if (!"Description" %in% names(df)) {
      rn <- gr$down |> rownames()
      df$Description <- if (!is.null(rn)) trimws(sub("^\\S+\\s*", "", rn)) else ""
    }
    last_cols <- c(setdiff(names(df), "Description"), "Description")
    df <- df[, last_cols, drop = FALSE]
    
    DT::datatable(df, options = list(pageLength = 10), selection = "single", rownames = FALSE)
  })
  
  
  output$dl_gage_up <- downloadHandler(
    filename = function() "GAGE_results_UP.csv",
    content  = function(f) readr::write_csv(as.data.frame(gageRes()$up), f)
  )
  
  output$dl_gage_down <- downloadHandler(
    filename = function() "GAGE_results_DOWN.csv",
    content  = function(f) readr::write_csv(as.data.frame(gageRes()$down), f)
  )
  
  
  # ---- Update KEGG ID dropdown when results arrive ----
  observeEvent(gageRes(), ignoreInit = TRUE, {
    gr <- req(gageRes())
    get_ids <- function(df) {
      if (is.null(df) || !NROW(df)) return(character(0))
      if ("PathwayID" %in% names(df)) return(df$PathwayID)
      rn <- rownames(df); raw <- if (!is.null(rn)) rn else names(df)
      if (is.null(raw)) return(character(0))
      substr(raw, 1, 8)
    }
    ids <- unique(stats::na.omit(c(get_ids(gr$up), get_ids(gr$down))))
    updateSelectInput(session, "keggPathway",
                      choices  = ids,
                      selected = if (length(ids)) ids[[1]] else NULL)
  })
  
  # ---- Pathview image ----
  output$keggPathview <- renderImage({
    gr <- req(gageRes())
    fc <- gr$fc
    sp <- gr$species
    
    # Require a valid selection
    pid_raw <- input$keggPathway
    validate(need(!is.null(pid_raw) && length(pid_raw) == 1 && nzchar(pid_raw),
                  "Select a pathway to render."))
    pid <- substr(pid_raw, 1, 8)  # e.g. "dme01200"
    
    # Nothing to plot if fc is empty
    validate(need(length(fc) > 0, "No gene data to render."))
    
    tmpdir <- tempfile("pathview_"); dir.create(tmpdir)
    oldwd <- getwd(); setwd(tmpdir); on.exit(setwd(oldwd), add = TRUE)
    
    # Try native KEGG renderer first; if it errors, retry with graphviz
    pv_ok <- TRUE
    try({
      pathview::pathview(
        gene.data   = fc,
        pathway.id  = pid,
        species     = sp,
        gene.idtype = "entrez",
        kegg.native = TRUE,
        na.col      = "transparent",
        out.suffix  = "shiny"
      )
    }, silent = TRUE) -> try_native
    
    if (inherits(try_native, "try-error")) {
      pv_ok <- FALSE
    }
    
    if (!pv_ok) {
      try({
        pathview::pathview(
          gene.data   = fc,
          pathway.id  = pid,
          species     = sp,
          gene.idtype = "entrez",
          kegg.native = FALSE,      # fallback renderer
          na.col      = "transparent",
          out.suffix  = "shiny-fallback"
        )
      }, silent = TRUE) -> try_fallback
      
      validate(need(!inherits(try_fallback, "try-error"),
                    "Pathview failed to render this pathway. Try another pathway."))
    }
    
    # Prefer the data-coloured overlay(s) that include 'pathview' in the filename
    pngs <- list.files(tmpdir, pattern = "\\.png$", full.names = TRUE)
    overlay <- pngs[grepl(paste0("^", pid, ".*pathview.*\\.png$"), basename(pngs))]
    png_file <- if (length(overlay)) overlay[which.max(file.mtime(overlay))] else pngs[which.max(file.mtime(pngs))]
    validate(need(!is.na(png_file) && file.exists(png_file), "No image produced by pathview."))
    
    list(src = png_file, contentType = "image/png", alt = pid)
  }, deleteFile = FALSE)
  
  # ---- Download currently selected pathway image ----
  output$dl_pathview <- downloadHandler(
    filename = function() paste0("pathview_", substr(req(input$keggPathway), 1, 8), ".png"),
    content  = function(file) {
      gr  <- req(gageRes()); fc <- gr$fc; sp <- gr$species
      pid <- substr(req(input$keggPathway), 1, 8)
      tmpdir <- tempfile("pathview_"); dir.create(tmpdir)
      oldwd <- getwd(); setwd(tmpdir); on.exit(setwd(oldwd), add = TRUE)
      pathview::pathview(gene.data = fc, pathway.id = pid, species = sp,
                         kegg.native = TRUE, out.suffix = "shiny")
      
      # Prefer the *coloured overlay* for download
      pngs <- list.files(tmpdir, pattern = "\\.png$", full.names = TRUE)
      overlay <- pngs[grepl(paste0("^", pid, ".*pathview.*\\.png$"), basename(pngs))]
      png_file <- if (length(overlay)) overlay[which.max(file.mtime(overlay))] else pngs[which.max(file.mtime(pngs))]
      file.copy(png_file, file, overwrite = TRUE)
    }
  )
  
  # ============================================================
  ####----BOXPLOT TAB – server logic----####
  # ============================================================
  
  # Populate the gene selectize input and group selector when analysis completes
  observeEvent(analysisResults(), {
    req(analysisResults())
    gene_ids <- rownames(assay(analysisResults()$vsd))
    updateSelectizeInput(session, "bpGene",
                         choices  = gene_ids,
                         selected = NULL,
                         server   = TRUE)
    
    available_groups <- unique(as.character(colData(analysisResults()$dds)$Group))
    updateSelectInput(session, "bpGroups",
                      choices  = available_groups,
                      selected = available_groups)
  })
  
  # Reactive: build the boxplot data frame for the selected gene
  bpData <- reactive({
    req(analysisResults(), input$bpGene)
    vsd <- analysisResults()$vsd
    validate(need(input$bpGene %in% rownames(assay(vsd)),
                  "Selected gene not found in VST matrix."))
    validate(need(length(input$bpGroups) > 0,
                  "Please select at least one group to display."))
    
    expr_vals <- assay(vsd)[input$bpGene, ]
    meta      <- as.data.frame(colData(vsd))
    
    df <- data.frame(
      Sample     = colnames(vsd),
      Expression = as.numeric(expr_vals),
      Group      = meta$Group,
      stringsAsFactors = FALSE
    )
    
    # Filter to selected groups and preserve factor level order
    df <- df[df$Group %in% input$bpGroups, , drop = FALSE]
    df$Group <- factor(df$Group, levels = input$bpGroups)
    df
  })
  
  # Reactive: build the ggplot object (shared between render and download)
  bpPlotObj <- reactive({
    req(bpData())
    df <- bpData()
    
    n_groups <- length(unique(df$Group))
    
    # Build colour vector from chosen palette
    pal_name <- input$bpPalette
    
    if (pal_name %in% c("npg", "aaas", "lancet", "jco", "d3")) {
      # ggsci palettes
      fill_scale  <- switch(pal_name,
                            npg    = ggsci::scale_fill_npg(),
                            aaas   = ggsci::scale_fill_aaas(),
                            lancet = ggsci::scale_fill_lancet(),
                            jco    = ggsci::scale_fill_jco(),
                            d3     = ggsci::scale_fill_d3())
      color_scale <- switch(pal_name,
                            npg    = ggsci::scale_color_npg(),
                            aaas   = ggsci::scale_color_aaas(),
                            lancet = ggsci::scale_color_lancet(),
                            jco    = ggsci::scale_color_jco(),
                            d3     = ggsci::scale_color_d3())
    } else if (pal_name == "viridis") {
      fill_scale  <- scale_fill_viridis_d()
      color_scale <- scale_color_viridis_d()
    } else {
      # RColorBrewer palettes
      max_n <- RColorBrewer::brewer.pal.info[pal_name, "maxcolors"]
      if (n_groups <= max_n) {
        cols <- RColorBrewer::brewer.pal(max(3, n_groups), pal_name)[1:n_groups]
      } else {
        cols <- colorRampPalette(RColorBrewer::brewer.pal(max_n, pal_name))(n_groups)
      }
      names(cols) <- levels(df$Group)
      fill_scale  <- scale_fill_manual(values = cols)
      color_scale <- scale_color_manual(values = cols)
    }
    
    p <- ggplot(df, aes(x = Group, y = Expression, fill = Group)) +
      geom_boxplot(
        alpha        = input$bpFillAlpha,
        lwd          = input$bpLineWidth,
        outlier.size = if (input$bpOutlierSize == 0) NA else input$bpOutlierSize,
        outlier.shape = if (input$bpOutlierSize == 0) NA else 16
      ) +
      geom_jitter(colour = "black",
                  width = input$bpJitterWidth,
                  size  = input$bpPointSize,
                  alpha = input$bpPointAlpha) +
      fill_scale +
      color_scale +
      theme_minimal(base_size = input$bpAxisTextSize) +
      theme(
        plot.title      = element_text(face = "bold", size = input$bpTitleSize),
        axis.title      = element_text(face = "bold", size = input$bpAxisTitleSize),
        axis.text       = element_text(size = input$bpAxisTextSize),
        axis.text.x = element_blank(),
        legend.text     = element_text(size = input$bpLegendTextSize),
        legend.title    = element_text(face = "bold", size = input$bpLegendTextSize + 1),
        panel.grid.major.x = element_blank()
      ) +
      labs(
        title = paste("Expression of", input$bpGene),
        x     = "Group",
        y     = "VST-normalised expression"
      )
    
    # Apply manual Y-axis limits if provided
    y_min <- input$bpYmin
    y_max <- input$bpYmax
    if (!is.na(y_min) || !is.na(y_max)) {
      p <- p + coord_cartesian(
        ylim = c(
          if (!is.na(y_min)) y_min else NULL,
          if (!is.na(y_max)) y_max else NULL
        )
      )
    }
    
    p
  })
  
  # Dynamic UI wrapper so width/height respond to sliders
  output$bpPlotUI <- renderUI({
    plotOutput("bpPlot",
               width  = paste0(input$bpWidth, "px"),
               height = paste0(input$bpHeight, "px"))
  })
  
  # Render the plot
  output$bpPlot <- renderPlot({
    req(bpPlotObj())
    bpPlotObj()
  }, res = 96)
  
  # Download handler
  output$dl_boxplot <- downloadHandler(
    filename = function() {
      paste0("boxplot_", input$bpGene, "_", Sys.Date(), ".png")
    },
    content = function(file) {
      ggsave(file, plot = bpPlotObj(),
             width  = input$bpWidth / 96,
             height = input$bpHeight / 96,
             dpi    = input$bpDPI,
             device = "png",
             bg     = "white")
    }
  )
  
  # ============================================================
  ####----COMPARE CONTRASTS – server logic----####
  # ============================================================
  
  # --- Reactive stores ---
  extraContrasts <- reactiveVal(list())   # list of contrast specs added by user
  vennGenesets   <- reactiveVal(NULL)     # named list of gene-symbol vectors per contrast
  vennSets       <- reactiveVal(NULL)     # the Venn set membership breakdown
  cmpGageRes     <- reactiveVal(NULL)     # GAGE results for selected gene set
  cmpGseaRes     <- reactiveVal(NULL)     # GSEA results for selected gene set
  cmpSelectedGenes <- reactiveVal(NULL)   # DEG data.frame for selected Venn region
  
  # --- Dynamic UI: numerator / denominator selects for adding contrasts ---
  output$cmpNumeratorUI <- renderUI({
    req(input$groupOrder)
    selectInput("cmpNumerator", "Numerator (treatment):", choices = input$groupOrder)
  })
  output$cmpDenominatorUI <- renderUI({
    req(input$groupOrder)
    selectInput("cmpDenominator", "Denominator (reference):", choices = input$groupOrder)
  })
  
  # --- Add a contrast ---
  observeEvent(input$addContrastBtn, {
    req(input$cmpNumerator, input$cmpDenominator)
    if (input$cmpNumerator == input$cmpDenominator) {
      showNotification("Numerator and denominator must be different groups.", type = "error")
      return()
    }
    label <- paste0(input$cmpNumerator, "_vs_", input$cmpDenominator)
    new_entry <- list(
      label     = label,
      numerator = input$cmpNumerator,
      denominator = input$cmpDenominator,
      lfc       = input$cmpLFC,
      padj      = input$cmpPadj
    )
    current <- extraContrasts()
    # Avoid duplicate labels
    if (any(sapply(current, `[[`, "label") == label)) {
      showNotification(paste("Contrast", label, "already added."), type = "warning")
      return()
    }
    extraContrasts(c(current, list(new_entry)))
    showNotification(paste("Added contrast:", label), type = "message")
  })
  
  observeEvent(input$clearContrastsBtn, {
    extraContrasts(list())
    vennGenesets(NULL)
    vennSets(NULL)
    showNotification("All extra contrasts cleared.", type = "message")
  })
  
  # --- Show table of contrasts (primary + extras) ---
  output$contrastListTable <- renderTable({
    req(analysisResults())
    primary <- data.frame(
      Label       = paste0(input$contrastNumerator, "_vs_", input$contrastDenominator, " [PRIMARY]"),
      Numerator   = input$contrastNumerator,
      Denominator = input$contrastDenominator,
      LFC         = input$lfcThreshold,
      Padj        = input$padjThreshold,
      stringsAsFactors = FALSE
    )
    extras <- extraContrasts()
    if (length(extras) == 0) return(primary)
    extra_df <- do.call(rbind, lapply(extras, function(x) {
      data.frame(Label = x$label, Numerator = x$numerator,
                 Denominator = x$denominator, LFC = x$lfc, Padj = x$padj,
                 stringsAsFactors = FALSE)
    }))
    rbind(primary, extra_df)
  })
  
  # ---- Helper: run a DESeq2 contrast and return sig gene symbols ----
  run_contrast_degs <- function(dds, numerator, denominator, lfc_thr, padj_thr, 
                                direction = "both", apply_shrink = FALSE, shrink_method = "ashr",
                                filter_mode = "default") {
    contrast_vec <- c("Group", numerator, denominator)
    
    # Build results() call with appropriate filtering
    res_args <- list(
      dds,
      lfcThreshold    = lfc_thr,
      altHypothesis   = "greaterAbs",
      alpha           = padj_thr,
      contrast        = contrast_vec
    )
    if (filter_mode == "ihw") {
      res_args$independentFiltering <- TRUE
      res_args$filterFun <- ihw
    } else if (filter_mode == "default") {
      res_args$independentFiltering <- TRUE
    } else {
      res_args$independentFiltering <- FALSE
    }
    
    res_c <- do.call(results, res_args)
    res_df <- as.data.frame(res_c)
    res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
    
    # Apply LFC shrinkage if requested
    if (isTRUE(apply_shrink)) {
      res_shrunk_c <- tryCatch({
        lfcShrink(dds, contrast = contrast_vec, type = shrink_method,
                  svalue = (shrink_method == "ashr"), lfcThreshold = lfc_thr, res = res_c)
      }, error = function(e) NULL)
      
      if (!is.null(res_shrunk_c)) {
        shrunk_lfc <- setNames(res_shrunk_c$log2FoldChange, rownames(res_shrunk_c))
        res_df$shrunkLFC <- shrunk_lfc[rownames(res_df)]
      }
    }
    
    if (direction == "both") {
      sig <- res_df[res_df$padj < padj_thr & abs(res_df$log2FoldChange) >= lfc_thr, ]
    } else if (direction == "up") {
      sig <- res_df[res_df$padj < padj_thr & res_df$log2FoldChange >= lfc_thr, ]
    } else {
      sig <- res_df[res_df$padj < padj_thr & res_df$log2FoldChange <= -lfc_thr, ]
    }
    list(genes = rownames(sig), res_df = res_df, sig_df = sig)
  }
  
  # ---- Run Venn / Euler ----
  observeEvent(input$runVennBtn, {
    req(analysisResults())
    dds <- analysisResults()$dds
    dir <- input$vennDEGdirection
    
    withProgress(message = "Computing contrasts for Venn...", value = 0, {
      
      # Shrinkage settings
      do_shrink    <- isTRUE(isolate(input$applyLfcShrink))
      shrink_meth  <- isolate(input$shrinkMethod)
      filt_mode    <- isolate(input$deseqfilter)
      
      # Primary contrast
      primary_label <- paste0(input$contrastNumerator, "_vs_", input$contrastDenominator)
      primary_data  <- run_contrast_degs(dds, 
                                         input$contrastNumerator, input$contrastDenominator,
                                         input$cmpLFC, input$cmpPadj, dir,
                                         apply_shrink = do_shrink, shrink_method = shrink_meth,
                                         filter_mode = filt_mode)
      genesets  <- list()
      sig_dfs   <- list()   # store per-contrast significant results with correct stats
      tested    <- list()   # per-contrast genes actually tested (non-NA padj) — GO universe
      genesets[[primary_label]] <- primary_data$genes
      sig_dfs[[primary_label]]  <- primary_data$sig_df
      tested[[primary_label]]   <- rownames(primary_data$res_df)
      
      extras <- extraContrasts()
      incProgress(0.3)
      
      for (i in seq_along(extras)) {
        x <- extras[[i]]
        dat <- run_contrast_degs(dds, x$numerator, x$denominator, x$lfc, x$padj, dir,
                                 apply_shrink = do_shrink, shrink_method = shrink_meth,
                                 filter_mode = filt_mode)
        genesets[[x$label]] <- dat$genes
        sig_dfs[[x$label]]  <- dat$sig_df
        tested[[x$label]]   <- rownames(dat$res_df)
        incProgress(0.3 / max(length(extras), 1))
      }
      
      vennGenesets(genesets)
      
      # Compute set membership
      all_genes <- unique(unlist(genesets))
      membership_mat <- sapply(genesets, function(gs) all_genes %in% gs)
      rownames(membership_mat) <- all_genes
      vennSets(list(genesets = genesets, sig_dfs = sig_dfs, tested = tested,
                    membership = membership_mat))
      
      incProgress(0.4)
    })
    
    showNotification("Venn diagram ready.", type = "message")
  })
  
  output$vennPlot <- renderPlot({
    req(vennSets())
    gs <- vennSets()$genesets
    validate(need(length(gs) >= 2, "Please add at least one extra contrast and click 'Draw Diagram'."))
    
    if (input$vennType == "venn") {
      ggVennDiagram::ggVennDiagram(gs, label_alpha = 0) +
        scale_fill_gradient(low = "#DDF093", high = "#638475") +
        coord_equal(clip = "off") +
        theme_void() +
        theme(
          legend.position = "none",
          plot.margin = margin(t = 30, r = 80, b = 30, l = 180, unit = "pt")  # <- more padding
        )
    } else {
      fit <- eulerr::euler(gs)
      plot(fit,
           fills = list(fill = RColorBrewer::brewer.pal(min(length(gs), 8), "Set2"), alpha = 0.5),
           edges = list(col = "black", lex = 2),
           quantities = TRUE,
           labels = list(font = 2))
    }
  })
  
  output$dl_venn <- downloadHandler(
    filename = function() paste0("venn_diagram_", Sys.Date(), ".png"),
    content = function(file) {
      req(vennSets())
      gs <- vennSets()$genesets
      png(file, width = 1800, height = 1400, res = 150)
      if (input$vennType == "euler") {
        fit <- eulerr::euler(gs)
        print(plot(fit,
                   fills = list(fill = RColorBrewer::brewer.pal(min(length(gs), 8), "Set2"), alpha = 0.5),
                   edges = list(col = "black", lex = 2),
                   quantities = TRUE,
                   labels = list(font = 2)))
      } else {
        p <- ggVennDiagram::ggVennDiagram(gs, label_alpha = 0) +
          scale_fill_gradient(low = "#DDF093", high = "#638475") +
          theme_void() + theme(legend.position = "none")
        print(p)
      }
      dev.off()
    }
  )
  
  # ---- Venn set selector ----
  # Build human-readable names for all Venn regions
  venn_region_choices <- reactive({
    req(vennSets())
    gs <- vennSets()$genesets
    nms <- names(gs)
    n <- length(nms)
    regions <- list()
    for (i in 1:n) {
      combos <- combn(n, i, simplify = FALSE)
      for (co in combos) {
        label <- paste(nms[co], collapse = " ∩ ")
        if (i < n) label <- paste0(label, " (unique to these)")
        regions[[label]] <- co
      }
    }
    # Add "all shared" shortcut at top if >2
    regions
  })
  
  output$vennSetSelectorUI <- renderUI({
    req(vennSets())
    gs <- vennSets()$genesets
    nms <- names(gs)
    
    tagList(
      radioButtons("vennSetMode", "Gene set type:",
                   choices = c("Shared across ALL contrasts" = "all_shared",
                               "Shared between selected contrasts" = "selected_shared",
                               "Unique to one contrast" = "unique"),
                   selected = "all_shared"),
      conditionalPanel(
        condition = "input.vennSetMode == 'selected_shared'",
        checkboxGroupInput("vennSharedContrasts", "Select contrasts (2 or more):",
                           choices = nms, selected = nms[1:min(2, length(nms))]),
        helpText("Genes must be significant in ALL ticked contrasts and in NONE of the unticked contrasts (exclusive overlap).")
      ),
      conditionalPanel(
        condition = "input.vennSetMode == 'unique'",
        selectInput("vennUniqueContrast", "Unique to:", choices = nms, selected = nms[1])
      ),
      conditionalPanel(
        condition = "input.vennSetMode != 'unique'",
        selectInput("vennConcordance", "Direction filter (shared sets):",
                    choices = c(
                      "All shared (average stats)"     = "all",
                      "Concordant UP in all contrasts" = "up",
                      "Concordant DOWN in all contrasts" = "down",
                      "Discordant only (mixed direction)" = "discordant"
                    ),
                    selected = "all"),
        helpText("Concordant: gene goes same direction in every relevant contrast.")
      )
    )
  })
  
  # Reactive to build the choice string from the new UI inputs
  vennSetChoice <- reactive({
    mode <- input$vennSetMode
    if (is.null(mode)) return(NULL)
    if (mode == "all_shared") return("ALL_SHARED")
    if (mode == "unique") {
      req(input$vennUniqueContrast)
      return(paste0("UNIQUE__", input$vennUniqueContrast))
    }
    if (mode == "selected_shared") {
      sel <- input$vennSharedContrasts
      validate(need(length(sel) >= 2, "Please select at least 2 contrasts."))
      return(paste0("PAIR__", paste(sel, collapse = "|||")))
    }
    NULL
  })
  
  # Helper to extract genes for a region choice
  extract_venn_genes <- function(gs, choice) {
    nms <- names(gs)
    if (choice == "ALL_SHARED") {
      return(Reduce(intersect, gs))
    }
    if (startsWith(choice, "UNIQUE__")) {
      focal <- sub("^UNIQUE__", "", choice)
      others <- setdiff(nms, focal)
      unique_genes <- gs[[focal]]
      for (o in others) unique_genes <- setdiff(unique_genes, gs[[o]])
      return(unique_genes)
    }
    if (startsWith(choice, "PAIR__")) {
      pair_nms <- strsplit(sub("^PAIR__", "", choice), "\\|\\|\\|")[[1]]
      shared <- Reduce(intersect, gs[pair_nms])
      # Exclude genes that also appear in other contrasts (exclusive overlap)
      others <- setdiff(nms, pair_nms)
      for (o in others) shared <- setdiff(shared, gs[[o]])
      return(shared)
    }
    character(0)
  }
  
  # ── Helper: classify concordance for shared gene sets ──────────────────────
  # Returns a data frame (one row per gene) with:
  #   GeneID, Direction_<contrast> columns (UP/DOWN), Concordance (concordant_up/down/discordant)
  #   plus mean log2FoldChange, mean stat, mean padj across contrasts
  build_shared_gene_table <- function(chosen_genes, src_names, sig_dfs) {
    parts <- lapply(src_names, function(nm) {
      df <- sig_dfs[[nm]]
      df <- df[rownames(df) %in% chosen_genes, , drop = FALSE]
      if (nrow(df) == 0) return(NULL)
      df$GeneID   <- rownames(df)
      df$Contrast <- nm
      df[, c("GeneID", "Contrast", "log2FoldChange", "stat", "padj",
             intersect(c("baseMean", "lfcSE", "pvalue"), names(df)))]
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) return(NULL)
    
    long_df <- do.call(rbind, parts)
    rownames(long_df) <- NULL
    
    # Wide summary: one row per gene
    lfc_wide <- reshape(long_df[, c("GeneID", "Contrast", "log2FoldChange")],
                        idvar = "GeneID", timevar = "Contrast", direction = "wide")
    names(lfc_wide) <- gsub("log2FoldChange.", "LFC_", names(lfc_wide), fixed = TRUE)
    
    padj_wide <- reshape(long_df[, c("GeneID", "Contrast", "padj")],
                         idvar = "GeneID", timevar = "Contrast", direction = "wide")
    names(padj_wide) <- gsub("padj.", "padj_", names(padj_wide), fixed = TRUE)
    
    stat_wide <- reshape(long_df[, c("GeneID", "Contrast", "stat")],
                         idvar = "GeneID", timevar = "Contrast", direction = "wide")
    names(stat_wide) <- gsub("stat.", "stat_", names(stat_wide), fixed = TRUE)
    
    # Direction per contrast
    lfc_cols <- grep("^LFC_", names(lfc_wide), value = TRUE)
    dir_wide  <- lfc_wide
    for (col in lfc_cols) {
      nm  <- sub("^LFC_", "", col)
      dir_wide[[paste0("Direction_", nm)]] <- ifelse(dir_wide[[col]] > 0, "UP ↑", "DOWN ↓")
    }
    
    # Concordance: all UP, all DOWN, or discordant
    dir_cols   <- grep("^Direction_", names(dir_wide), value = TRUE)
    directions <- dir_wide[, dir_cols, drop = FALSE]
    dir_wide$Concordance <- apply(directions, 1, function(row) {
      vals <- unique(row)
      if (length(vals) == 1 && vals == "UP ↑")   return("Concordant UP ↑")
      if (length(vals) == 1 && vals == "DOWN ↓") return("Concordant DOWN ↓")
      return("Discordant ↕")
    })
    
    # Mean stats
    lfc_mat  <- as.matrix(lfc_wide[, lfc_cols, drop = FALSE])
    stat_mat <- as.matrix(stat_wide[, grep("^stat_", names(stat_wide)), drop = FALSE])
    padj_mat <- as.matrix(padj_wide[, grep("^padj_", names(padj_wide)), drop = FALSE])
    dir_wide$mean_log2FoldChange <- rowMeans(lfc_mat,  na.rm = TRUE)
    dir_wide$mean_stat           <- rowMeans(stat_mat, na.rm = TRUE)
    dir_wide$mean_padj           <- rowMeans(padj_mat, na.rm = TRUE)
    
    # Merge padj columns in
    merged <- merge(dir_wide, padj_wide, by = "GeneID")
    merged <- merge(merged,   stat_wide, by = "GeneID")
    
    # Reorder: GeneID, Concordance, Direction_*, LFC_*, padj_*, stat_*, means
    first_cols  <- c("GeneID", "Concordance")
    dir_c  <- grep("^Direction_", names(merged), value = TRUE)
    lfc_c  <- grep("^LFC_",       names(merged), value = TRUE)
    padj_c <- grep("^padj_",      names(merged), value = TRUE)
    stat_c <- grep("^stat_",      names(merged), value = TRUE)
    mean_c <- c("mean_log2FoldChange", "mean_stat", "mean_padj")
    merged <- merged[, c(first_cols, dir_c, lfc_c, padj_c, stat_c, mean_c)]
    merged
  }
  
  # ── Helper: apply concordance filter to a wide gene table ───────────────────
  apply_concordance_filter <- function(gene_df, concordance_choice) {
    if (concordance_choice == "all")        return(gene_df)
    if (concordance_choice == "up")         return(gene_df[gene_df$Concordance == "Concordant UP ↑",   , drop = FALSE])
    if (concordance_choice == "down")       return(gene_df[gene_df$Concordance == "Concordant DOWN ↓", , drop = FALSE])
    if (concordance_choice == "discordant") return(gene_df[gene_df$Concordance == "Discordant ↕",      , drop = FALSE])
    gene_df
  }
  
  # Load genes for selected region
  observeEvent(input$loadVennGenesBtn, {
    req(vennSets(), analysisResults())
    vs       <- vennSets()
    gs       <- vs$genesets
    sig_dfs  <- vs$sig_dfs
    choice   <- vennSetChoice()
    req(choice)
    chosen_genes <- extract_venn_genes(gs, choice)
    
    if (length(chosen_genes) == 0) {
      showNotification("No genes in this set.", type = "warning")
      cmpSelectedGenes(NULL)
      return()
    }
    
    if (startsWith(choice, "UNIQUE__")) {
      # Unique set: one row per gene, stats from that contrast only
      focal   <- sub("^UNIQUE__", "", choice)
      src_df  <- sig_dfs[[focal]]
      gene_df <- src_df[rownames(src_df) %in% chosen_genes, , drop = FALSE]
      gene_df$GeneID   <- rownames(gene_df)
      gene_df$Contrast <- focal
      gene_df <- gene_df[, c("GeneID", "Contrast", setdiff(names(gene_df), c("GeneID", "Contrast")))]
      rownames(gene_df) <- NULL
      
    } else {
      # Shared set: wide table with concordance annotation
      src_names <- if (choice == "ALL_SHARED") names(gs) else strsplit(sub("^PAIR__", "", choice), "\\|\\|\\|")[[1]]
      gene_df   <- build_shared_gene_table(chosen_genes, src_names, sig_dfs)
      
      if (is.null(gene_df) || nrow(gene_df) == 0) {
        showNotification("No matching genes found in contrast results.", type = "warning")
        cmpSelectedGenes(NULL)
        return()
      }
      
      # Apply concordance filter
      conc_choice <- if (!is.null(input$vennConcordance)) input$vennConcordance else "all"
      gene_df <- apply_concordance_filter(gene_df, conc_choice)
      
      if (nrow(gene_df) == 0) {
        showNotification("No genes match the selected direction filter.", type = "warning")
        cmpSelectedGenes(NULL)
        return()
      }
    }
    
    cmpSelectedGenes(gene_df)
    showNotification(paste(nrow(gene_df), "genes loaded."), type = "message")
  })
  
  output$vennGenesTable <- DT::renderDataTable({
    req(cmpSelectedGenes())
    DT::datatable(cmpSelectedGenes(), options = list(pageLength = 10), rownames = FALSE)
  })
  
  output$dl_venn_genes <- downloadHandler(
    filename = function() paste0("venn_genes_", Sys.Date(), ".csv"),
    content  = function(f) readr::write_csv(req(cmpSelectedGenes()), f)
  )
  
  # ---- Volcano plot coloured by Venn membership ----
  output$vennVolcContrastUI <- renderUI({
    req(vennSets())
    selectInput("vennVolcContrast", "Choose contrast to plot:", 
                choices = names(vennSets()$genesets))
  })
  
  # Context selector: which gene set scope to use for shared/unique classification
  output$vennVolcContextUI <- renderUI({
    req(vennSets())
    gs  <- vennSets()$genesets
    nms <- names(gs)
    
    choices <- c("All contrasts (any sharing counts)" = "ALL_OTHER")
    for (nm in nms) choices[paste0("Unique vs: ", nm, " only")] <- paste0("PAIR__", nm)
    if (length(nms) > 1) {
      pairs <- combn(nms, 2, simplify = FALSE)
      for (p in pairs) {
        lbl <- paste0("Shared between: ", paste(p, collapse = " & "))
        choices[lbl] <- paste0("CTX_PAIR__", paste(p, collapse = "|||"))
      }
    }
    choices["Shared across ALL contrasts"] <- "CTX_ALL_SHARED"
    
    tagList(
      selectInput("vennVolcContext", "Classify shared/unique relative to:",
                  choices = choices, selected = "ALL_OTHER"),
      helpText("Match this to your 'Select gene set' choice above for consistency.")
    )
  })
  
  observeEvent(input$runCmpVolcBtn, {
    req(vennSets(), analysisResults())
    output$cmpVolcanoPlot <- renderPlot({
      gs    <- vennSets()$genesets
      dds   <- analysisResults()$dds
      focal <- input$vennVolcContrast
      
      # Get the contrast spec
      all_contrasts <- c(
        list(list(label = paste0(input$contrastNumerator, "_vs_", input$contrastDenominator),
                  numerator = input$contrastNumerator, denominator = input$contrastDenominator,
                  lfc = input$lfcThreshold, padj = input$padjThreshold)),
        extraContrasts()
      )
      spec <- Filter(function(x) x$label == focal, all_contrasts)[[1]]
      
      # Inherit global filtering setting
      filt_mode <- isolate(input$deseqfilter)
      cmp_volc_res_args <- list(
        dds,
        lfcThreshold    = spec$lfc,
        altHypothesis   = "greaterAbs",
        alpha           = spec$padj,
        contrast        = c("Group", spec$numerator, spec$denominator)
      )
      if (filt_mode == "ihw") {
        cmp_volc_res_args$independentFiltering <- TRUE
        cmp_volc_res_args$filterFun <- ihw
      } else if (filt_mode == "default") {
        cmp_volc_res_args$independentFiltering <- TRUE
      } else {
        cmp_volc_res_args$independentFiltering <- FALSE
      }
      
      res_c <- as.data.frame(do.call(results, cmp_volc_res_args))
      res_c <- res_c[!is.na(res_c$padj) & !is.na(res_c$log2FoldChange), ]
      res_c$GeneID <- rownames(res_c)
      
      # Optionally compute shrunken LFC for x-axis and/or s-values for y-axis
      want_shrunk_x <- isTRUE(input$cmpVolcUseShrunk) && isTRUE(isolate(input$applyLfcShrink))
      want_svalue_y <- isTRUE(input$cmpVolcYaxis == "svalue")
      need_shrink   <- want_shrunk_x || want_svalue_y
      
      res_shrunk_c <- NULL
      use_shrunk <- FALSE
      use_svalue_cmp <- FALSE
      
      if (need_shrink && isTRUE(isolate(input$applyLfcShrink))) {
        # res_raw for lfcShrink — plain results() with filtering inherited
        raw_args <- list(dds, contrast = c("Group", spec$numerator, spec$denominator), alpha = spec$padj)
        if (filt_mode == "ihw") {
          raw_args$independentFiltering <- TRUE
          raw_args$filterFun <- ihw
        } else if (filt_mode == "default") {
          raw_args$independentFiltering <- TRUE
        } else {
          raw_args$independentFiltering <- FALSE
        }
        res_raw <- do.call(results, raw_args)
        res_shrunk_c <- tryCatch({
          sm <- isolate(input$shrinkMethod)
          lfcShrink(dds, contrast = c("Group", spec$numerator, spec$denominator),
                    type = sm, svalue = (sm == "ashr"), lfcThreshold    = spec$lfc, res = res_raw)
        }, error = function(e) NULL)
      }
      
      # X-axis: shrunken LFC or original
      if (want_shrunk_x && !is.null(res_shrunk_c)) {
        shrunk_lfc <- setNames(res_shrunk_c$log2FoldChange, rownames(res_shrunk_c))
        res_c$plot_lfc <- shrunk_lfc[rownames(res_c)]
        use_shrunk <- TRUE
      } else {
        res_c$plot_lfc <- res_c$log2FoldChange
        if (isTRUE(input$cmpVolcUseShrunk) && !isTRUE(isolate(input$applyLfcShrink))) {
          showNotification("Enable 'Apply LFC shrinkage' in the sidebar to use shrunken LFCs.", type = "warning", duration = 6)
        }
      }
      
      # Y-axis: s-value or padj
      if (want_svalue_y && !is.null(res_shrunk_c) && "svalue" %in% colnames(res_shrunk_c)) {
        svals <- setNames(res_shrunk_c$svalue, rownames(res_shrunk_c))
        res_c$svalue <- svals[rownames(res_c)]
        use_svalue_cmp <- TRUE
      } else if (want_svalue_y) {
        showNotification("s-values not available. Enable ashr shrinkage and re-run. Falling back to adjusted p-value.",
                         type = "warning", duration = 6)
      }
      
      # Compute -log10(padj), handling padj == 0
      padj_was_zero <- res_c$padj == 0
      min_nonzero_padj <- min(res_c$padj[res_c$padj > 0], na.rm = TRUE)
      res_c$padj_safe <- ifelse(padj_was_zero, min_nonzero_padj, res_c$padj)
      res_c$neg_log10_padj <- -log10(res_c$padj_safe)
      
      if (use_svalue_cmp) {
        sv_was_zero <- !is.na(res_c$svalue) & res_c$svalue == 0
        min_nonzero_sv <- min(res_c$svalue[res_c$svalue > 0], na.rm = TRUE)
        res_c$plot_y <- -log10(ifelse(sv_was_zero, min_nonzero_sv, res_c$svalue))
        res_c$capped <- sv_was_zero
        y_lab_cmp <- "-log10(s-value)"
      } else {
        res_c$plot_y <- res_c$neg_log10_padj
        res_c$capped <- padj_was_zero
        y_lab_cmp <- "-log10(adjusted p-value)"
      }
      
      # Determine shared vs unique membership with concordance for shared genes.
      # The context (input$vennVolcContext) controls which contrasts count as "other":
      #   ALL_OTHER      -> any other contrast that has the gene counts as sharing
      #   CTX_PAIR__A|||B -> only contrasts A and B count (pairwise scope)
      #   CTX_ALL_SHARED  -> only genes in ALL contrasts are "shared"; rest are unique
      #   PAIR__X         -> focal is compared only against X (gene unique if absent from X)
      
      vs_local      <- vennSets()
      sig_dfs_local <- vs_local$sig_dfs
      ctx           <- if (!is.null(input$vennVolcContext)) input$vennVolcContext else "ALL_OTHER"
      
      # Determine which other contrasts to check against, based on context
      all_other_nms <- setdiff(names(gs), focal)
      
      context_nms <- if (ctx == "ALL_OTHER") {
        all_other_nms
      } else if (ctx == "CTX_ALL_SHARED") {
        all_other_nms   # shared = in every other contrast; handled below
      } else if (startsWith(ctx, "CTX_PAIR__")) {
        pair_members <- strsplit(sub("^CTX_PAIR__", "", ctx), "\\|\\|\\|")[[1]]
        setdiff(pair_members, focal)   # only the other member(s) of this pair
      } else if (startsWith(ctx, "PAIR__")) {
        # "Unique vs X only" - compare focal against just X
        nm_x <- sub("^PAIR__", "", ctx)
        if (nm_x == focal) all_other_nms else c(nm_x)
      } else {
        all_other_nms
      }
      
      focal_genes <- gs[[focal]]
      concordant_up <- concordant_down <- discordant <- unique_genes <- character(0)
      
      for (g in focal_genes) {
        focal_lfc <- res_c$log2FoldChange[res_c$GeneID == g]
        if (length(focal_lfc) == 0 || is.na(focal_lfc)) next
        focal_dir <- sign(focal_lfc)
        
        # Check presence/direction in the context contrasts only
        other_dirs <- sapply(context_nms, function(nm) {
          v <- sig_dfs_local[[nm]]$log2FoldChange[rownames(sig_dfs_local[[nm]]) == g]
          if (length(v) == 0) return(NA_real_) else sign(v[1])
        })
        
        if (ctx == "CTX_ALL_SHARED") {
          # "Shared" only if present in ALL context contrasts
          if (any(is.na(other_dirs))) {
            unique_genes <- c(unique_genes, g)
          } else if (all(other_dirs == focal_dir)) {
            if (focal_dir > 0) concordant_up   <- c(concordant_up,   g)
            else               concordant_down <- c(concordant_down, g)
          } else {
            discordant <- c(discordant, g)
          }
        } else {
          # "Shared" if present in at least one context contrast
          other_dirs_present <- other_dirs[!is.na(other_dirs)]
          if (length(other_dirs_present) == 0) {
            unique_genes <- c(unique_genes, g)
          } else if (all(other_dirs_present == focal_dir)) {
            if (focal_dir > 0) concordant_up   <- c(concordant_up,   g)
            else               concordant_down <- c(concordant_down, g)
          } else {
            discordant <- c(discordant, g)
          }
        }
      }
      
      res_c$Category <- "Not significant"
      res_c$Category[res_c$GeneID %in% unique_genes]    <- paste0("Unique to ", focal)
      res_c$Category[res_c$GeneID %in% concordant_up]   <- "Shared concordant UP ↑"
      res_c$Category[res_c$GeneID %in% concordant_down] <- "Shared concordant DOWN ↓"
      res_c$Category[res_c$GeneID %in% discordant]      <- "Shared discordant ↕"
      
      # Top genes to label
      sig_rows <- res_c[res_c$Category != "Not significant", ]
      top_lab  <- head(sig_rows[order(sig_rows$padj), "GeneID"], input$cmpVolcTop)
      res_c$label <- ifelse(res_c$GeneID %in% top_lab, res_c$GeneID, "")
      
      unique_col_name <- paste0("Unique to ", focal)
      cat_colors <- c(
        "Not significant"                 = "grey75",
        "Shared concordant UP ↑"     = "#2166ac",
        "Shared concordant DOWN ↓"   = "#d6604d",
        "Shared discordant ↕"        = "#9970ab"
      )
      cat_colors[unique_col_name] <- "#f4a736"
      
      x_lab <- if (use_shrunk) "Shrunken Log2 Fold Change" else "Log2 Fold Change"
      
      ggplot(res_c, aes(x = plot_lfc, y = plot_y, colour = Category, label = label)) +
        {if (any(res_c$capped, na.rm = TRUE))
          list(
            geom_point(aes(shape = capped), size = input$cmpVolcPtSz, alpha = 0.7),
            scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                               labels = c("FALSE" = "Within range", "TRUE" = "Capped (p = 0)"),
                               guide = guide_legend(title = NULL, order = 2))
          )
          else
            geom_point(size = input$cmpVolcPtSz, alpha = 0.7)
        } +
        ggrepel::geom_text_repel(size = 3, max.overlaps = 20, show.legend = FALSE) +
        scale_colour_manual(values = cat_colors) +
        geom_vline(xintercept = c(-spec$lfc, spec$lfc), linetype = "dashed", colour = "grey40") +
        geom_hline(yintercept = -log10(spec$padj), linetype = "dashed", colour = "grey40") +
        theme_minimal(base_size = 13) +
        labs(title = paste("Volcano:", focal),
             x = x_lab, y = y_lab_cmp,
             colour = "Gene category")
    })
  })
  
  # ---- Downstream selector UI ----
  output$dsSetSelectorUI <- renderUI({
    # Allow rendering if EITHER venn sets or interaction results exist
    req((!is.null(vennSets())) || (!is.null(ixnRes())))
    
    has_venn <- !is.null(vennSets())
    has_ixn  <- !is.null(ixnRes())
    
    nms <- if (has_venn) names(vennSets()$genesets) else character(0)
    
    # Build mode choices dynamically
    mode_choices <- character(0)
    if (has_venn) {
      mode_choices <- c(mode_choices,
                        "Shared across ALL contrasts"      = "all_shared",
                        "Shared between selected contrasts" = "selected_shared",
                        "Unique to one contrast"           = "unique")
    }
    if (has_ixn) {
      mode_choices <- c(mode_choices,
                        "Interaction contrast" = "interaction")
    }
    
    default_sel <- if (has_ixn && !has_venn) "interaction" else unname(mode_choices[1])
    
    tagList(
      radioButtons("dsSetMode", "Gene set source:",
                   choices  = mode_choices,
                   selected = default_sel),
      conditionalPanel(
        condition = "input.dsSetMode == 'selected_shared'",
        checkboxGroupInput("dsSharedContrasts", "Select contrasts (2 or more):",
                           choices = nms, selected = nms[1:min(2, length(nms))]),
        helpText("Exclusive overlap: genes in ALL ticked contrasts and NONE of the unticked.")
      ),
      conditionalPanel(
        condition = "input.dsSetMode == 'unique'",
        selectInput("dsUniqueContrast", "Unique to:", choices = nms, selected = nms[1])
      ),
      conditionalPanel(
        condition = "input.dsSetMode != 'unique' && input.dsSetMode != 'interaction'",
        selectInput("dsConcordance", "Direction filter for downstream analyses:",
                    choices = c(
                      "All shared (average stats)"        = "all",
                      "Concordant UP in all contrasts"    = "up",
                      "Concordant DOWN in all contrasts"  = "down",
                      "Discordant only (mixed direction)" = "discordant"
                    ),
                    selected = "all"),
        helpText("Filters which genes are passed to GO / GSEA / GAGE based on directional concordance across contrasts.")
      ),
      conditionalPanel(
        condition = "input.dsSetMode == 'interaction'",
        selectInput("dsIxnDirection", "Direction filter:",
                    choices = c("All"  = "all",
                                "Upregulated only"   = "up",
                                "Downregulated only" = "down"),
                    selected = "all"),
        helpText("Uses genes from the interaction contrast results. Stats (LFC, stat, padj) are from the interaction test itself.")
      ),
      p(em("Tip: load genes above first to preview concordance before running analyses."))
    )
  })
  
  # Reactive to build the choice string from the downstream UI inputs
  dsSetChoice <- reactive({
    mode <- input$dsSetMode
    if (is.null(mode)) return(NULL)
    if (mode == "all_shared") return("ALL_SHARED")
    if (mode == "interaction") return("INTERACTION")
    if (mode == "unique") {
      req(input$dsUniqueContrast)
      return(paste0("UNIQUE__", input$dsUniqueContrast))
    }
    if (mode == "selected_shared") {
      sel <- input$dsSharedContrasts
      validate(need(length(sel) >= 2, "Please select at least 2 contrasts."))
      return(paste0("PAIR__", paste(sel, collapse = "|||")))
    }
    NULL
  })
  
  # Helper: build the GO over-representation universe for a gene set.
  # The universe is the set of genes that *could* have entered the DE set, i.e.
  # genes actually tested (non-NA padj) in the contrast(s) that define it:
  #   - INTERACTION      : genes tested in the interaction contrast
  #   - UNIQUE__<A>      : genes tested in A (membership requires sig in A;
  #                        "not sig elsewhere" does not require being tested there)
  #   - PAIR__<A|||B...> : genes tested in every selected contrast (intersection)
  #   - ALL_SHARED       : genes tested in every contrast (intersection)
  # Gene IDs are mapped to Entrez via res_entrez, the same mapping (and gene
  # lengths) used everywhere else, so the covariate stays aligned.
  build_go_universe <- function(choice, universe_gene_ids) {
    res_entrez <- analysisResults()$res_entrez
    re <- res_entrez[res_entrez$GeneIDs %in% universe_gene_ids & !is.na(res_entrez$ENTREZID),
                     c("GeneIDs", "ENTREZID", "gene_lengths")]
    re <- re[!duplicated(re$ENTREZID), , drop = FALSE]
    appendLog(sprintf("Compare GO universe (%s): %d tested genes, %d with Entrez IDs.",
                      choice, length(unique(universe_gene_ids)), nrow(re)))
    list(universe_entrez  = as.character(re$ENTREZID),
         universe_lengths = setNames(as.numeric(re$gene_lengths), re$ENTREZID))
  }
  
  venn_tested_genes <- function(vs, choice) {
    tested <- vs$tested
    if (is.null(tested)) {
      # Fallback (shouldn't occur): genes tested in the primary contrast
      re <- analysisResults()$res_entrez
      return(unique(re$GeneIDs[!is.na(re$padj)]))
    }
    contrib <- if (choice == "ALL_SHARED") {
      names(tested)
    } else if (startsWith(choice, "UNIQUE__")) {
      sub("^UNIQUE__", "", choice)
    } else if (startsWith(choice, "PAIR__")) {
      strsplit(sub("^PAIR__", "", choice), "\\|\\|\\|")[[1]]
    } else {
      names(tested)
    }
    Reduce(intersect, tested[contrib])
  }
  
  # Helper: get ENTREZ IDs for a selected Venn region or interaction result
  get_entrez_for_set <- function(choice) {
    req(analysisResults())
    
    # ---- Interaction contrast pathway ----
    if (choice == "INTERACTION") {
      req(ixnRes())
      ixn_df     <- ixnRes()
      
      # Significant genes (for GO ORA)
      sig_df     <- ixn_df[ixn_df$significant == TRUE, , drop = FALSE]
      
      # Apply direction filter to the sig set only (for GO)
      dir_filter <- if (!is.null(input$dsIxnDirection)) input$dsIxnDirection else "all"
      if (dir_filter == "up")   sig_df <- sig_df[sig_df$log2FoldChange > 0, , drop = FALSE]
      if (dir_filter == "down") sig_df <- sig_df[sig_df$log2FoldChange < 0, , drop = FALSE]
      
      validate(need(nrow(sig_df) > 0,
                    "No significant interaction genes (try relaxing thresholds or direction filter)."))
      
      symbols    <- sig_df$GeneID
      res_entrez <- analysisResults()$res_entrez
      orgdb_name <- isolate(input$organism)
      orgdb      <- get(orgdb_name)
      from_type  <- detect_gene_id_type(symbols)$orgdb
      mapped     <- clusterProfiler::bitr(symbols, fromType = from_type, toType = "ENTREZID", OrgDb = orgdb)
      
      # For GSEA/GAGE: use ALL genes (not just significant) so ranking is complete
      all_genes  <- ixn_df$GeneID
      all_mapped <- clusterProfiler::bitr(all_genes, fromType = from_type, toType = "ENTREZID", OrgDb = orgdb)
      
      # Build the stats table defensively — columns vary with shrinkage settings
      # (stat is dropped by ashr; shrunkLFC is only present when shrinkage was applied).
      all_stats_df <- data.frame(
        GeneIDs        = ixn_df$GeneID,
        log2FoldChange = ixn_df$log2FoldChange,
        stringsAsFactors = FALSE
      )
      for (col in c("stat", "pvalue", "padj", "shrunkLFC")) {
        if (col %in% names(ixn_df)) all_stats_df[[col]] <- ixn_df[[col]]
      }
      rownames(all_stats_df) <- all_stats_df$GeneIDs
      
      res_entrez_subset <- merge(all_stats_df, all_mapped, by.x = "GeneIDs", by.y = from_type, all.x = FALSE)
      res_entrez_subset <- merge(res_entrez_subset,
                                 res_entrez[, c("GeneIDs", "gene_lengths")],
                                 by = "GeneIDs", all.x = TRUE)
      
      # ixn_df is already restricted to non-NA padj, so its GeneIDs are the tested set
      uni <- build_go_universe(choice, ixn_df$GeneID)
      
      return(list(symbols = symbols, entrez = mapped$ENTREZID, mapped = mapped,
                  res_entrez_subset = res_entrez_subset,
                  universe_entrez = uni$universe_entrez,
                  universe_lengths = uni$universe_lengths))
    }
    
    # ---- Venn-based pathway (original logic) ----
    req(vennSets())
    vs         <- vennSets()
    gs         <- vs$genesets
    sig_dfs    <- vs$sig_dfs
    symbols    <- extract_venn_genes(gs, choice)
    res_entrez <- analysisResults()$res_entrez  # kept for gene_lengths / universe
    orgdb_name <- isolate(input$organism)
    orgdb      <- get(orgdb_name)
    
    from_type <- detect_gene_id_type(symbols)$orgdb
    
    mapped <- clusterProfiler::bitr(symbols, fromType = from_type, toType = "ENTREZID", OrgDb = orgdb)
    
    # Build a stats subset using the correct contrast sig_dfs
    # For downstream ranking (GSEA/GAGE), pool genes from all relevant contrasts
    # and use mean stat/LFC when a gene appears in multiple contrasts.
    if (startsWith(choice, "UNIQUE__")) {
      focal    <- sub("^UNIQUE__", "", choice)
      src_df   <- sig_dfs[[focal]]
      cols_to_keep <- intersect(c("log2FoldChange", "stat", "padj", "shrunkLFC"), names(src_df))
      stats_df <- src_df[rownames(src_df) %in% symbols, cols_to_keep, drop = FALSE]
      stats_df$GeneIDs <- rownames(stats_df)
    } else {
      src_names <- if (choice == "ALL_SHARED") names(gs) else strsplit(sub("^PAIR__", "", choice), "\\|\\|\\|")[[1]]
      
      # Build wide concordance table to apply direction filter
      wide_tbl <- build_shared_gene_table(symbols, src_names, sig_dfs)
      
      # Apply concordance filter (uses input$vennConcordance if available)
      conc_choice <- if (!is.null(input$dsConcordance)) input$dsConcordance else "all"
      wide_tbl <- apply_concordance_filter(wide_tbl, conc_choice)
      
      if (is.null(wide_tbl) || nrow(wide_tbl) == 0) {
        validate(need(FALSE, "No genes remain after concordance filter. Try a less restrictive direction filter."))
      }
      
      # Use mean stats for ranking in GSEA/GAGE
      stats_df <- data.frame(
        GeneIDs        = wide_tbl$GeneID,
        log2FoldChange = wide_tbl$mean_log2FoldChange,
        stat           = wide_tbl$mean_stat,
        padj           = wide_tbl$mean_padj,
        stringsAsFactors = FALSE
      )
      
      # Compute mean shrunkLFC across contrasts if available
      has_shrunk <- any(vapply(sig_dfs[src_names], function(df) "shrunkLFC" %in% names(df), logical(1)))
      if (has_shrunk) {
        shrunk_vals <- lapply(src_names, function(nm) {
          df <- sig_dfs[[nm]]
          if ("shrunkLFC" %in% names(df)) {
            setNames(df[rownames(df) %in% symbols, "shrunkLFC"], 
                     rownames(df)[rownames(df) %in% symbols])
          } else NULL
        })
        shrunk_vals <- Filter(Negate(is.null), shrunk_vals)
        if (length(shrunk_vals) > 0) {
          all_shrunk <- do.call(c, shrunk_vals)
          mean_shrunk <- tapply(all_shrunk, names(all_shrunk), mean, na.rm = TRUE)
          stats_df$shrunkLFC <- as.numeric(mean_shrunk[stats_df$GeneIDs])
        }
      }
      
      rownames(stats_df) <- stats_df$GeneIDs
      # Restrict symbols to filtered set
      symbols <- wide_tbl$GeneID
    }
    
    # Merge with ENTREZID mapping
    res_entrez_subset <- merge(stats_df, mapped, by.x = "GeneIDs", by.y = from_type, all.x = FALSE)
    # Also pull gene_lengths from the master res_entrez
    res_entrez_subset <- merge(res_entrez_subset, 
                               res_entrez[, c("GeneIDs", "gene_lengths")], 
                               by = "GeneIDs", all.x = TRUE)
    
    uni <- build_go_universe(choice, venn_tested_genes(vs, choice))
    
    list(symbols = symbols, entrez = mapped$ENTREZID, mapped = mapped,
         res_entrez_subset = res_entrez_subset,
         universe_entrez = uni$universe_entrez,
         universe_lengths = uni$universe_lengths)
  }
  
  # ---- Compare GO ----
  observeEvent(input$runCmpGOBtn, {
    req(analysisResults())
    req(!is.null(vennSets()) || !is.null(ixnRes()))
    withProgress(message = "Running GO on selected gene set...", value = 0, {
      info <- get_entrez_for_set(dsSetChoice())
      sp   <- isolate(goSpeciesCode())
      direction <- isolate(input$cmpGOdirection)
      
      # Universe = genes tested in the contrast(s) defining this set (see build_go_universe)
      universe_entrez <- info$universe_entrez
      validate(need(length(universe_entrez) > 0,
                    "Empty GO universe: no tested genes with Entrez IDs for this set."))
      
      # If lengths are unavailable (plain count table), set covariate to NULL
      cov_vec <- info$universe_lengths[universe_entrez]
      covariate_arg <- if (all(is.na(cov_vec))) NULL else cov_vec
      
      if (is.null(covariate_arg)) {
        showNotification("GO running without length-bias correction (no gene lengths available).",
                         type = "warning", duration = 6)
      }
      
      # Use the res_entrez_subset which has LFC info for direction splitting
      sub_res <- info$res_entrez_subset
      
      # Helper to run goana
      run_cmp_goana <- function(entrez_ids, label) {
        validate(need(length(entrez_ids) >= 2,
                      paste0("Fewer than 2 ", label, " genes with Entrez IDs; cannot run GO.")))
        limma::goana(de = entrez_ids, species = sp,
                     universe = universe_entrez,
                     covariate = covariate_arg)
      }
      
      if (direction == "split") {
        up_entrez   <- sub_res$ENTREZID[sub_res$log2FoldChange > 0]
        down_entrez <- sub_res$ENTREZID[sub_res$log2FoldChange < 0]
        go_up   <- run_cmp_goana(up_entrez,   "upregulated")
        go_down <- run_cmp_goana(down_entrez, "downregulated")
        cmp_go_data <- list(go_up = go_up, go_down = go_down, direction = "split")
      } else if (direction == "up") {
        up_entrez <- sub_res$ENTREZID[sub_res$log2FoldChange > 0]
        go_res <- run_cmp_goana(up_entrez, "upregulated")
        cmp_go_data <- list(go_results = go_res, direction = "up")
      } else if (direction == "down") {
        down_entrez <- sub_res$ENTREZID[sub_res$log2FoldChange < 0]
        go_res <- run_cmp_goana(down_entrez, "downregulated")
        cmp_go_data <- list(go_results = go_res, direction = "down")
      } else {
        go_res <- run_cmp_goana(info$entrez, "all")
        cmp_go_data <- list(go_results = go_res, direction = "both")
      }
      
      incProgress(0.9)
      
      output$cmpGOplotUI <- renderUI({
        h <- if (cmp_go_data$direction == "split") "900px" else "450px"
        plotOutput("cmpGOplot", height = h)
      })
      
      output$cmpGOplot <- renderPlot({
        if (cmp_go_data$direction == "split") {
          topgo_up   <- limma::topGO(cmp_go_data$go_up,   ontology = input$cmpGOont, number = input$cmpGOnum)
          topgo_down <- limma::topGO(cmp_go_data$go_down, ontology = input$cmpGOont, number = input$cmpGOnum)
          topgo_up$Direction   <- "Upregulated"
          topgo_down$Direction <- "Downregulated"
          combined <- rbind(topgo_up, topgo_down)
          combined$Direction <- factor(combined$Direction, levels = c("Upregulated", "Downregulated"))
          
          ggplot(combined, aes(x = reorder(Term, -log10(P.DE)), y = -log10(P.DE), fill = Direction)) +
            geom_bar(stat = "identity") +
            coord_flip() +
            facet_wrap(~ Direction, ncol = 1, scales = "free_y") +
            scale_fill_manual(values = c("Upregulated" = "#d73027", "Downregulated" = "#4575b4")) +
            theme_minimal(base_size = 13) +
            theme(legend.position = "none",
                  strip.text = element_text(face = "bold", size = 13)) +
            labs(x = "GO Term", y = "-log10(p-value)",
                 title = paste("GO", input$cmpGOont, "(split) –", dsSetChoice()))
        } else {
          topgo <- limma::topGO(cmp_go_data$go_results, ontology = input$cmpGOont, number = input$cmpGOnum)
          dir_label <- switch(cmp_go_data$direction, "up" = " (Up)", "down" = " (Down)", "")
          bar_fill  <- switch(cmp_go_data$direction, "up" = "#d73027", "down" = "#4575b4", "#638475")
          
          ggplot(topgo, aes(x = reorder(Term, -log10(P.DE)), y = -log10(P.DE))) +
            geom_bar(stat = "identity", fill = bar_fill) +
            coord_flip() + theme_minimal(base_size = 13) +
            labs(x = "GO Term", y = "-log10(p-value)",
                 title = paste0("GO ", input$cmpGOont, dir_label, " – ", dsSetChoice()))
        }
      })
      
      output$cmpGOtable <- DT::renderDataTable({
        if (cmp_go_data$direction == "split") {
          topgo_up   <- limma::topGO(cmp_go_data$go_up,   ontology = input$cmpGOont, number = Inf)
          topgo_down <- limma::topGO(cmp_go_data$go_down, ontology = input$cmpGOont, number = Inf)
          topgo_up$Direction   <- "Upregulated"
          topgo_down$Direction <- "Downregulated"
          topgo <- rbind(topgo_up, topgo_down)
        } else {
          topgo <- limma::topGO(cmp_go_data$go_results, ontology = input$cmpGOont, number = Inf)
        }
        DT::datatable(topgo, options = list(pageLength = 10, scrollX = TRUE))
      })
      
      output$dl_cmp_go <- downloadHandler(
        filename = function() paste0("cmp_GO_", Sys.Date(), ".csv"),
        content  = function(f) {
          if (cmp_go_data$direction == "split") {
            topgo_up   <- limma::topGO(cmp_go_data$go_up,   ontology = input$cmpGOont, number = Inf)
            topgo_down <- limma::topGO(cmp_go_data$go_down, ontology = input$cmpGOont, number = Inf)
            topgo_up$Direction   <- "Upregulated"
            topgo_down$Direction <- "Downregulated"
            topgo <- rbind(topgo_up, topgo_down)
          } else {
            topgo <- as.data.frame(cmp_go_data$go_results)
          }
          readr::write_csv(topgo, f)
        }
      )
      showNotification("GO complete.", type = "message")
    })
  })
  
  # ---- Compare GSEA ----
  observeEvent(input$runCmpGseaBtn, {
    req(analysisResults())
    req(!is.null(vennSets()) || !is.null(ixnRes()))
    withProgress(message = "Running GSEA on selected gene set...", value = 0, {
      info       <- get_entrez_for_set(dsSetChoice())
      orgdb_name <- isolate(input$organism)
      orgdb      <- get(orgdb_name)
      
      sub_res <- info$res_entrez_subset
      validate(need(nrow(sub_res) >= input$cmpGseaMin, 
                    "Not enough genes in this set for GSEA."))
      
      metric_col <- input$cmpGseaMetric
      if (!metric_col %in% names(sub_res)) {
        msg <- if (metric_col == "shrunkLFC") {
          "Shrunken LFCs not available for this gene set. Enable 'Apply LFC shrinkage' and re-run."
        } else if (metric_col == "stat") {
          "Wald 'stat' is not available for this gene set (it's dropped by ashr shrinkage). Pick 'log2FoldChange' or 'shrunkLFC'."
        } else {
          paste0("Ranking metric '", metric_col, "' is not available for this gene set.")
        }
        showNotification(msg, type = "error", duration = 8)
        return()
      }
      m <- sub_res[[metric_col]]
      names(m) <- sub_res$ENTREZID
      m <- m[is.finite(m)]
      m <- tapply(m, names(m), max)
      m <- sort(setNames(as.vector(m), names(m)), decreasing = TRUE)
      
      validate(need(length(m) >= input$cmpGseaMin,
                    "Not enough ranked genes to run GSEA."))
      
      # Run the appropriate GSEA — each branch wrapped in tryCatch
      gse <- NULL
      
      if (input$cmpGseaType == "GO") {
        gse <- tryCatch({
          clusterProfiler::gseGO(
            geneList     = m,
            OrgDb        = orgdb,
            keyType      = "ENTREZID",
            ont          = input$cmpGseaOnt,
            minGSSize    = input$cmpGseaMin,
            maxGSSize    = input$cmpGseaMax,
            pvalueCutoff = input$cmpGseaP,
            verbose      = FALSE
          )
        }, error = function(e) {
          showNotification(paste("GO GSEA failed:", e$message),
                           type = "error", duration = NULL)
          NULL
        })
        
      } else if (input$cmpGseaType == "Wiki Pathways") {
        validate(need(nzchar(input$cmpWikiorg),
                      "Please select an organism for WikiPathways."))
        gse <- tryCatch({
          clusterProfiler::gseWP(
            geneList     = m,
            organism     = input$cmpWikiorg,
            minGSSize    = input$cmpGseaMin,
            maxGSSize    = input$cmpGseaMax,
            pvalueCutoff = input$cmpGseaP,
            verbose      = FALSE
          )
        }, error = function(e) {
          showNotification(paste("WikiPathways GSEA failed:", e$message),
                           type = "error", duration = NULL)
          NULL
        })
        
      } else if (input$cmpGseaType == "KEGG") {
        gse <- tryCatch({
          clusterProfiler::gseKEGG(
            geneList     = m,
            organism     = input$cmpKeggorg,
            keyType      = "ncbi-geneid",
            minGSSize    = input$cmpGseaMin,
            maxGSSize    = input$cmpGseaMax,
            pvalueCutoff = input$cmpGseaP,
            verbose      = FALSE
          )
        }, error = function(e) {
          showNotification(paste("KEGG GSEA failed:", e$message),
                           type = "error", duration = NULL)
          NULL
        })
      }
      
      # Store result (possibly NULL) in reactiveVal
      cmpGseaRes(gse)
      
      # Update term selector only if we have results
      if (!is.null(gse)) {
        df <- as.data.frame(gse)
        updateSelectizeInput(session, "cmpGseaTerm",
                             choices = df$ID, selected = head(df$ID, 1), server = TRUE)
        showNotification("GSEA complete.", type = "message")
      } else {
        updateSelectizeInput(session, "cmpGseaTerm", choices = NULL)
      }
      
      output$cmpGseaDotplot <- renderPlot({
        gse_local <- cmpGseaRes()
        validate(need(!is.null(gse_local), "No GSEA results to display."))
        df_check <- as.data.frame(gse_local)
        validate(need(nrow(df_check) > 0, "No significant GSEA terms found."))
        n_show <- min(input$cmpGseaNum, nrow(df_check))
        enrichplot::dotplot(gse_local, showCategory = n_show, color = "NES") +
          ggplot2::scale_fill_gradient2(
            low = "blue3", mid = "white", high = "red3",
            midpoint = 0, name = "NES"
          )
      })
      output$cmpGseaEnrichPlot <- renderPlot({
        gse_local <- cmpGseaRes()
        validate(
          need(!is.null(gse_local), "No GSEA results to display."),
          need(input$cmpGseaTerm, "Select a term to display.")
        )
        df_check <- as.data.frame(gse_local)
        validate(need(nrow(df_check) > 0, "No significant GSEA terms found."))
        validate(need(input$cmpGseaTerm %in% df_check$ID, "Selected term not found in results."))
        enrichplot::gseaplot2(gse_local, geneSetID = input$cmpGseaTerm, title = input$cmpGseaTerm)
      })
      output$cmpGseaTable <- DT::renderDataTable({
        gse_local <- cmpGseaRes()
        validate(need(!is.null(gse_local), "No GSEA results to display."))
        DT::datatable(as.data.frame(gse_local), options = list(pageLength = 10))
      })
      output$dl_cmp_gsea <- downloadHandler(
        filename = function() paste0("cmp_GSEA_", Sys.Date(), ".csv"),
        content  = function(f) {
          gse_local <- cmpGseaRes()
          if (is.null(gse_local)) return()
          readr::write_csv(as.data.frame(gse_local), f)
        }
      )
      incProgress(0.9)
    })
  })
  
  # ---- Compare GAGE ----
  observeEvent(input$runCmpGageBtn, {
    req(analysisResults())
    req(!is.null(vennSets()) || !is.null(ixnRes()))
    withProgress(message = "Running GAGE on selected gene set...", value = 0, {
      info       <- get_entrez_for_set(dsSetChoice())
      orgdb_name <- isolate(input$organism)
      
      # Choose KEGG prefix
      sp_prefix <- switch(orgdb_name,
                          "org.Rn.eg.db" = "rno",
                          "org.Mm.eg.db" = "mmu",
                          "org.Hs.eg.db" = "hsa",
                          "org.Dm.eg.db" = "dme",
                          "org.Dr.eg.db" = "dre",
                          "hsa"
      )
      
      kg <- gage::kegg.gsets(sp_prefix, id.type = "entrez")
      gsets <- kg$kg.sets[kg$sigmet.idx]
      
      sub_res    <- info$res_entrez_subset
      metric_col <- input$cmpGageMetric
      if (!metric_col %in% names(sub_res)) {
        msg <- if (metric_col == "shrunkLFC") {
          "Shrunken LFCs not available for this gene set. Enable 'Apply LFC shrinkage' and re-run."
        } else if (metric_col == "stat") {
          "Wald 'stat' is not available for this gene set (it's dropped by ashr shrinkage). Pick 'log2FoldChange' or 'shrunkLFC'."
        } else {
          paste0("Ranking metric '", metric_col, "' is not available for this gene set.")
        }
        showNotification(msg, type = "error", duration = 8)
        return()
      }
      fc_vec     <- sub_res[[metric_col]]
      names(fc_vec) <- sub_res$ENTREZID
      fc_vec <- fc_vec[is.finite(fc_vec)]
      
      validate(need(length(fc_vec) >= input$cmpGageMin, 
                    "Not enough genes with Entrez IDs for GAGE."))
      
      qcut <- input$cmpGageP
      gr <- gage::gage(fc_vec, gsets = gsets,
                       same.dir   = input$cmpGageSameDir,
                       set.size   = c(input$cmpGageMin, input$cmpGageMax))
      
      sig_up   <- as.data.frame(gr$greater)
      sig_down <- as.data.frame(gr$less)
      
      if ("q.val" %in% names(sig_up))   sig_up   <- sig_up[!is.na(sig_up$q.val)   & sig_up$q.val   <= qcut, , drop = FALSE]
      if ("q.val" %in% names(sig_down)) sig_down <- sig_down[!is.na(sig_down$q.val) & sig_down$q.val <= qcut, , drop = FALSE]
      
      # Safe column assignment - guard against 0-row data frames
      if (nrow(sig_up) > 0) {
        rn_up <- rownames(sig_up)
        sig_up$PathwayID   <- substr(rn_up, 1, 8)
        sig_up$Direction   <- "Up"
        sig_up$Description <- trimws(sub("^\\S+\\s*", "", rn_up))
      }
      if (nrow(sig_down) > 0) {
        rn_down <- rownames(sig_down)
        sig_down$PathwayID   <- substr(rn_down, 1, 8)
        sig_down$Direction   <- "Down"
        sig_down$Description <- trimws(sub("^\\S+\\s*", "", rn_down))
      }
      cmpGageRes(list(up = sig_up, down = sig_down, fc = fc_vec, species = sp_prefix))
      
      all_ids <- unique(c(sig_up$PathwayID, sig_down$PathwayID))
      updateSelectInput(session, "cmpKeggPathway",
                        choices  = all_ids,
                        selected = if (length(all_ids)) all_ids[[1]] else NULL)
      
      output$cmpGageUpTable <- DT::renderDataTable({
        if (!NROW(sig_up)) return(DT::datatable(data.frame(Message = "None"), options = list(dom = "t"), rownames = FALSE))
        DT::datatable(sig_up, options = list(pageLength = 10), rownames = FALSE)
      })
      output$cmpGageDownTable <- DT::renderDataTable({
        if (!NROW(sig_down)) return(DT::datatable(data.frame(Message = "None"), options = list(dom = "t"), rownames = FALSE))
        DT::datatable(sig_down, options = list(pageLength = 10), rownames = FALSE)
      })
      
      incProgress(0.9)
      showNotification("GAGE complete.", type = "message")
    })
  })
  
  # ---- Pathview for Compare tab ----
  observeEvent(input$drawCmpPathviewBtn, {
    req(cmpGageRes())
    output$cmpPathviewImg <- renderImage({
      gr  <- cmpGageRes()
      fc  <- gr$fc
      sp  <- gr$species
      pid <- substr(req(input$cmpKeggPathway), 1, 8)
      validate(need(nzchar(pid), "Select a pathway."))
      validate(need(length(fc) > 0, "No fold change data."))
      
      tmpdir <- tempfile("cmp_pv_"); dir.create(tmpdir)
      oldwd  <- getwd(); setwd(tmpdir); on.exit(setwd(oldwd), add = TRUE)
      
      try(pathview::pathview(gene.data = fc, pathway.id = pid, species = sp,
                             gene.idtype = "entrez", kegg.native = TRUE,
                             out.suffix = "cmp_shiny"), silent = TRUE)
      
      pngs    <- list.files(tmpdir, pattern = "\\.png$", full.names = TRUE)
      overlay <- pngs[grepl(paste0("^", pid, ".*pathview.*\\.png$"), basename(pngs))]
      png_f   <- if (length(overlay)) overlay[which.max(file.mtime(overlay))] else pngs[which.max(file.mtime(pngs))]
      validate(need(length(png_f) && file.exists(png_f), "Pathview failed for this pathway."))
      list(src = png_f, contentType = "image/png", alt = pid)
    }, deleteFile = FALSE)
  })
  
  output$dl_cmp_pathview <- downloadHandler(
    filename = function() paste0("cmp_pathview_", substr(req(input$cmpKeggPathway), 1, 8), ".png"),
    content  = function(file) {
      gr  <- req(cmpGageRes()); fc <- gr$fc; sp <- gr$species
      pid <- substr(req(input$cmpKeggPathway), 1, 8)
      tmpdir <- tempfile("cmp_pv_dl_"); dir.create(tmpdir)
      oldwd  <- getwd(); setwd(tmpdir); on.exit(setwd(oldwd), add = TRUE)
      pathview::pathview(gene.data = fc, pathway.id = pid, species = sp,
                         kegg.native = TRUE, out.suffix = "cmp_dl")
      pngs    <- list.files(tmpdir, pattern = "\\.png$", full.names = TRUE)
      overlay <- pngs[grepl(paste0("^", pid, ".*pathview.*\\.png$"), basename(pngs))]
      png_f   <- if (length(overlay)) overlay[which.max(file.mtime(overlay))] else pngs[which.max(file.mtime(pngs))]
      file.copy(png_f, file, overwrite = TRUE)
    }
  )
  
  # ---- Interaction / Custom Contrast ----
  
  # Dynamic UI for the four group selectors (pairwise mode)
  output$ixnNum1UI <- renderUI({
    req(input$groupOrder)
    selectInput("ixnNum1", "Numerator:", choices = input$groupOrder)
  })
  output$ixnDen1UI <- renderUI({
    req(input$groupOrder)
    selectInput("ixnDen1", "Denominator:", choices = input$groupOrder)
  })
  output$ixnNum2UI <- renderUI({
    req(input$groupOrder)
    selectInput("ixnNum2", "Numerator:", choices = input$groupOrder)
  })
  output$ixnDen2UI <- renderUI({
    req(input$groupOrder)
    selectInput("ixnDen2", "Denominator:", choices = input$groupOrder)
  })
  
  # --- Custom contrast: dynamic weight inputs ---
  output$ixnCustomWeightsUI <- renderUI({
    req(input$groupOrder)
    grps <- input$groupOrder
    weight_inputs <- lapply(grps, function(g) {
      input_id <- paste0("ixnW_", make.names(g))
      numericInput(input_id, label = g, value = 0, step = 1)
    })
    do.call(tagList, weight_inputs)
  })
  
  # Helper: read current custom weights
  get_custom_weights <- reactive({
    req(input$groupOrder)
    grps <- input$groupOrder
    w <- sapply(grps, function(g) {
      id <- paste0("ixnW_", make.names(g))
      val <- input[[id]]
      if (is.null(val) || !is.finite(val)) 0 else val
    })
    setNames(w, grps)
  })
  
  # Show weight sum
  output$ixnWeightSum <- renderText({
    w <- get_custom_weights()
    s <- sum(w)
    if (abs(s) < 1e-10) {
      "Weights sum to 0 \u2714"
    } else {
      paste0("WARNING: Weights sum to ", round(s, 4), " (must be 0)")
    }
  })
  
  # Reference group selector for individual LFC columns
  output$ixnRefGroupUI <- renderUI({
    req(input$groupOrder)
    selectInput("ixnRefGroup", "Reference group:",
                choices = input$groupOrder,
                selected = tail(input$groupOrder, 1))
  })
  
  # --- Presets ---
  output$ixnPresetUI <- renderUI({
    req(input$groupOrder)
    n <- length(input$groupOrder)
    presets <- c("Epistasis / Non-additivity (4 groups)" = "epistasis")
    if (n >= 3) {
      presets <- c(presets,
                   "One vs average of others" = "one_vs_rest")
    }
    tagList(
      selectInput("ixnPreset", "Preset:", choices = presets),
      conditionalPanel(
        condition = "input.ixnPreset == 'epistasis'",
        helpText("Select which group is which:"),
        uiOutput("ixnEpistasisUI")
      ),
      conditionalPanel(
        condition = "input.ixnPreset == 'one_vs_rest'",
        helpText("Select the focal group (gets weight +1, others get \u22121/(n\u22121)):"),
        uiOutput("ixnOneVsRestUI")
      )
    )
  })
  
  output$ixnEpistasisUI <- renderUI({
    req(input$groupOrder)
    grps <- input$groupOrder
    tagList(
      selectInput("ixnEpiAB", "Combined (A+B):", choices = grps),
      selectInput("ixnEpiA",  "Single A:", choices = grps),
      selectInput("ixnEpiB",  "Single B:", choices = grps),
      selectInput("ixnEpiCtrl", "Control:", choices = grps)
    )
  })
  
  output$ixnOneVsRestUI <- renderUI({
    req(input$groupOrder)
    selectInput("ixnFocalGroup", "Focal group:", choices = input$groupOrder)
  })
  
  # Apply preset
  observeEvent(input$ixnApplyPresetBtn, {
    req(input$groupOrder, input$ixnPreset)
    grps <- input$groupOrder
    
    if (input$ixnPreset == "epistasis") {
      req(input$ixnEpiAB, input$ixnEpiA, input$ixnEpiB, input$ixnEpiCtrl)
      chosen <- c(input$ixnEpiAB, input$ixnEpiA, input$ixnEpiB, input$ixnEpiCtrl)
      if (length(unique(chosen)) < 4) {
        showNotification("All four groups must be different.", type = "error")
        return()
      }
      for (g in grps) {
        id <- paste0("ixnW_", make.names(g))
        val <- if (g == input$ixnEpiAB) 1
        else if (g == input$ixnEpiA) -1
        else if (g == input$ixnEpiB) -1
        else if (g == input$ixnEpiCtrl) 1
        else 0
        updateNumericInput(session, id, value = val)
      }
      showNotification("Epistasis weights applied: AB(+1), A(\u22121), B(\u22121), Ctrl(+1)",
                       type = "message")
      # Auto-set reference group to the control
      updateSelectInput(session, "ixnRefGroup", selected = input$ixnEpiCtrl)
      
    } else if (input$ixnPreset == "one_vs_rest") {
      req(input$ixnFocalGroup)
      n_others <- length(grps) - 1
      for (g in grps) {
        id <- paste0("ixnW_", make.names(g))
        val <- if (g == input$ixnFocalGroup) 1 else -1 / n_others
        updateNumericInput(session, id, value = round(val, 6))
      }
      showNotification("One-vs-rest weights applied.", type = "message")
    }
  })
  
  # --- Formula display (adapts to mode) ---
  output$ixnFormula <- renderText({
    mode <- input$ixnMode
    if (is.null(mode)) return("")
    
    if (mode == "pairwise") {
      req(input$ixnNum1, input$ixnDen1, input$ixnNum2, input$ixnDen2)
      paste0("Testing: (", input$ixnNum1, " \u2212 ", input$ixnDen1,
             ")  \u2212  (", input$ixnNum2, " \u2212 ", input$ixnDen2, ")")
    } else {
      w <- get_custom_weights()
      non_zero <- w[w != 0]
      if (length(non_zero) == 0) return("No weights set yet.")
      parts <- sapply(names(non_zero), function(g) {
        v <- non_zero[g]
        if (v == 1) g
        else if (v == -1) paste0("\u2212", g)
        else if (v > 0) paste0(round(v, 3), "\u00D7", g)
        else paste0("\u2212", round(abs(v), 3), "\u00D7", g)
      })
      paste0("Testing: ", paste(parts, collapse = "  +  "))
    }
  })
  
  ixnRes <- reactiveVal(NULL)
  
  observeEvent(input$runIxnBtn, {
    req(analysisResults())
    dds  <- analysisResults()$dds
    mode <- input$ixnMode
    
    withProgress(message = "Computing contrast...", value = 0, {
      
      # Get model matrix and Group factor
      mod_mat    <- model.matrix(design(dds), colData(dds))
      group_var  <- colData(dds)$Group
      grp_levels <- levels(group_var)
      
      # Compute mean model-matrix row for all group levels
      all_group_mean_rows <- sapply(grp_levels, function(g) {
        idx <- which(group_var == g)
        colMeans(mod_mat[idx, , drop = FALSE])
      })
      
      # ---- Build contrast vector depending on mode ----
      is_pairwise <- (mode == "pairwise")
      
      if (is_pairwise) {
        num1 <- input$ixnNum1; den1 <- input$ixnDen1
        num2 <- input$ixnNum2; den2 <- input$ixnDen2
        
        if (num1 == den1 || num2 == den2) {
          showNotification("Numerator and denominator must differ within each effect.",
                           type = "error"); return()
        }
        if (setequal(c(num1, den1), c(num2, den2))) {
          showNotification("The two effects are identical \u2014 nothing to compare.",
                           type = "error"); return()
        }
        
        needed  <- c(num1, den1, num2, den2)
        missing <- setdiff(needed, grp_levels)
        if (length(missing) > 0) {
          showNotification(paste("Missing group level(s):", paste(missing, collapse = ", ")),
                           type = "error"); return()
        }
        
        contrast_vec <- all_group_mean_rows[, num1] - all_group_mean_rows[, den1] -
          all_group_mean_rows[, num2] + all_group_mean_rows[, den2]
        
      } else {
        # Custom mode
        w <- get_custom_weights()
        if (abs(sum(w)) > 1e-6) {
          showNotification(
            paste0("Weights must sum to 0 (currently ", round(sum(w), 4), ")."),
            type = "error"); return()
        }
        if (all(w == 0)) {
          showNotification("All weights are zero.", type = "error"); return()
        }
        
        missing <- setdiff(names(w)[w != 0], grp_levels)
        if (length(missing) > 0) {
          showNotification(paste("Missing group level(s):", paste(missing, collapse = ", ")),
                           type = "error"); return()
        }
        
        # Build contrast: weighted sum of group mean-row vectors
        contrast_vec <- rep(0, ncol(mod_mat))
        names(contrast_vec) <- colnames(mod_mat)
        for (g in names(w)) {
          if (w[g] != 0) {
            contrast_vec <- contrast_vec + w[g] * all_group_mean_rows[, g]
          }
        }
      }
      
      incProgress(0.3)
      
      # ---- Run DESeq2 results ----
      res <- tryCatch({
        results(dds,
                contrast        = contrast_vec,
                alpha           = input$ixnPadj,
                lfcThreshold    = input$ixnLFC,
                altHypothesis   = "greaterAbs")
      }, error = function(e) {
        showNotification(paste("DESeq2 results() failed:", e$message),
                         type = "error", duration = NULL)
        NULL
      })
      
      if (is.null(res)) return()
      
      # Keep `res` unshrunken; store shrunken version alongside as `res_shrunk`.
      # This mirrors the main DE tab, preserves `stat` for downstream GSEA, and
      # lets users see both the MLE and the posterior estimate.
      res_shrunk <- NULL
      if (isTRUE(isolate(input$applyLfcShrink))) {
        shrink_method <- isolate(input$shrinkMethod)
        
        # Arbitrary interaction contrasts are numeric vectors, not single
        # coefficients — only ashr can shrink these directly. apeglm/normal
        # require the contrast to be a single name in resultsNames(dds).
        if (shrink_method != "ashr") {
          showNotification(
            paste0("Only 'ashr' can shrink arbitrary interaction contrasts. ",
                   "Falling back to ashr for this tab."),
            type = "warning", duration = 6)
          shrink_method <- "ashr"
        }
        
        appendLog(paste0("Applying LFC shrinkage (method: ", shrink_method, ")..."))
        
        res_shrunk <- tryCatch({
          lfcShrink(
            dds,
            contrast = contrast_vec,   # the SAME vector used for results() above
            type     = shrink_method,
            res      = res
            # Deliberately NOT setting svalue = TRUE — we need padj preserved.
            # Deliberately NOT re-passing lfcThreshold — already applied by results().
          )
        }, error = function(e) {
          showNotification(paste("LFC shrinkage failed:", e$message),
                           type = "error", duration = 8)
          appendLog(paste("LFC shrinkage failed:", e$message))
          NULL
        })
        
        if (!is.null(res_shrunk)) {
          appendLog("LFC shrinkage applied successfully.")
        } else {
          appendLog("Proceeding with unshrunken LFCs only.")
        }
      }
      
      incProgress(0.6)
      
      # Build the output from the UNSHRUNKEN results — preserves stat / pvalue / padj.
      res_df <- as.data.frame(res)
      res_df$GeneID <- rownames(res_df)
      res_df <- res_df[!is.na(res_df$padj), ]
      
      # Add shrunken LFC columns when available (mirrors main DE tab pattern).
      # `res_shrunk$log2FoldChange` returns an UNNAMED vector — we have to
      # reattach rownames before doing the character-index lookup, otherwise
      # the resulting column comes out all NA.
      if (!is.null(res_shrunk)) {
        shrunk_lfc   <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
        shrunk_lfcSE <- setNames(res_shrunk$lfcSE,          rownames(res_shrunk))
        res_df$shrunkLFC   <- shrunk_lfc[rownames(res_df)]
        res_df$shrunkLfcSE <- shrunk_lfcSE[rownames(res_df)]
      }
      
      # ---- Individual effect LFCs (pairwise mode only) ----
      if (is_pairwise) {
        contrast_eff1 <- all_group_mean_rows[, num1] - all_group_mean_rows[, den1]
        contrast_eff2 <- all_group_mean_rows[, num2] - all_group_mean_rows[, den2]
        
        # Always compute unshrunken per-effect LFCs
        res_eff1 <- results(dds, contrast = contrast_eff1)
        res_eff2 <- results(dds, contrast = contrast_eff2)
        
        # Optionally compute shrunken versions ALONGSIDE (don't overwrite).
        res_eff1_shrunk <- NULL
        res_eff2_shrunk <- NULL
        if (isTRUE(isolate(input$applyLfcShrink))) {
          appendLog("Shrinking per-effect LFCs (ashr)...")
          res_eff1_shrunk <- tryCatch(
            lfcShrink(dds, contrast = contrast_eff1, type = "ashr", res = res_eff1),
            error = function(e) {
              appendLog(paste("Shrink eff1 failed:", e$message)); NULL })
          res_eff2_shrunk <- tryCatch(
            lfcShrink(dds, contrast = contrast_eff2, type = "ashr", res = res_eff2),
            error = function(e) {
              appendLog(paste("Shrink eff2 failed:", e$message)); NULL })
        }
        
        eff1_label <- paste0("LFC_", num1, "_vs_", den1)
        eff2_label <- paste0("LFC_", num2, "_vs_", den2)
        
        # Unshrunken columns — always written
        res_df[[eff1_label]] <- res_eff1[rownames(res_df), "log2FoldChange"]
        res_df[[eff2_label]] <- res_eff2[rownames(res_df), "log2FoldChange"]
        
        # Shrunken companions — only when shrinkage succeeded
        if (!is.null(res_eff1_shrunk))
          res_df[[paste0(eff1_label, "_shrunk")]] <-
          res_eff1_shrunk[rownames(res_df), "log2FoldChange"]
        if (!is.null(res_eff2_shrunk))
          res_df[[paste0(eff2_label, "_shrunk")]] <-
          res_eff2_shrunk[rownames(res_df), "log2FoldChange"]
        
        # Use shrunken LFCs for Pattern classification when available — borderline
        # "opposite direction" calls get pulled toward zero, making Pattern more
        # conservative and trustworthy.
        lfc1 <- if (!is.null(res_eff1_shrunk)) res_df[[paste0(eff1_label, "_shrunk")]] else res_df[[eff1_label]]
        lfc2 <- if (!is.null(res_eff2_shrunk)) res_df[[paste0(eff2_label, "_shrunk")]] else res_df[[eff2_label]]
        res_df$Pattern <- dplyr::case_when(
          lfc1 > 0 & lfc2 > 0  ~ "Both UP (magnitude differs)",
          lfc1 < 0 & lfc2 < 0  ~ "Both DOWN (magnitude differs)",
          lfc1 > 0 & lfc2 < 0  ~ "Effect 1 UP / Effect 2 DOWN",
          lfc1 < 0 & lfc2 > 0  ~ "Effect 1 DOWN / Effect 2 UP",
          TRUE                  ~ "Near zero"
        )
      }
      
      # ---- Individual group-vs-reference LFCs (custom mode) ----
      if (!is_pairwise) {
        w <- get_custom_weights()
        active_groups <- names(w)[w != 0]
        ref_group <- if (!is.null(input$ixnRefGroup) && input$ixnRefGroup %in% grp_levels) {
          input$ixnRefGroup
        } else {
          grp_levels[1]
        }
        do_shrink <- isTRUE(isolate(input$applyLfcShrink))
        if (do_shrink) appendLog("Shrinking per-group LFCs (ashr)...")
        
        for (g in setdiff(active_groups, ref_group)) {
          eff_vec <- all_group_mean_rows[, g] - all_group_mean_rows[, ref_group]
          res_eff <- results(dds, contrast = eff_vec)
          
          # Optionally compute shrunken version ALONGSIDE (don't overwrite).
          res_eff_shrunk <- NULL
          if (do_shrink) {
            res_eff_shrunk <- tryCatch(
              lfcShrink(dds, contrast = eff_vec, type = "ashr", res = res_eff),
              error = function(e) {
                appendLog(paste("Shrink", g, "failed:", e$message)); NULL })
          }
          
          col_name <- paste0("LFC_", g, "_vs_", ref_group)
          res_df[[col_name]] <- res_eff[rownames(res_df), "log2FoldChange"]
          if (!is.null(res_eff_shrunk)) {
            res_df[[paste0(col_name, "_shrunk")]] <-
              res_eff_shrunk[rownames(res_df), "log2FoldChange"]
          }
        }
      }
      
      res_df$significant <- res_df$padj < input$ixnPadj &
        abs(res_df$log2FoldChange) >= input$ixnLFC
      res_df <- res_df[order(res_df$padj), ]
      
      # Move GeneID to first column
      res_df <- res_df[, c("GeneID", setdiff(names(res_df), "GeneID"))]
      
      ixnRes(res_df)
      incProgress(1)
    })
    
    showNotification(
      paste0("Contrast complete. ",
             sum(ixnRes()$significant, na.rm = TRUE), " significant genes."),
      type = "message")
  })
  
  # --- Interaction volcano plot ---
  output$ixnVolcano <- renderPlot({
    req(ixnRes())
    df <- ixnRes()
    
    df$neg_log10_padj <- -log10(df$padj)
    finite_max <- max(df$neg_log10_padj[is.finite(df$neg_log10_padj)], na.rm = TRUE)
    df$neg_log10_padj[!is.finite(df$neg_log10_padj)] <- finite_max + 1
    
    has_pattern <- "Pattern" %in% names(df)
    
    if (has_pattern) {
      # Pairwise mode: colour by interaction pattern
      df$PlotColour <- ifelse(df$significant, df$Pattern, "NS")
      pattern_colours <- c(
        "Both UP (magnitude differs)"    = "#E69F00",
        "Both DOWN (magnitude differs)"  = "#56B4E9",
        "Effect 1 UP / Effect 2 DOWN"    = "darkred",
        "Effect 1 DOWN / Effect 2 UP"    = "#009E73",
        "Near zero"                      = "#CC79A7",
        "NS"                             = "grey75"
      )
      present_levels <- intersect(names(pattern_colours), unique(df$PlotColour))
      df$PlotColour <- factor(df$PlotColour, levels = present_levels)
      colour_scale <- scale_colour_manual(values = pattern_colours[present_levels], name = "Pattern")
    } else {
      # Custom mode: simple sig/NS colouring
      df$PlotColour <- ifelse(df$significant, "Significant", "NS")
      df$PlotColour <- factor(df$PlotColour, levels = c("Significant", "NS"))
      colour_scale <- scale_colour_manual(
        values = c("Significant" = "firebrick", "NS" = "grey75"), name = "")
    }
    
    # Determine which LFC column to plot on the x-axis
    use_shrunk <- isTRUE(input$ixnVolcUseShrunk) && "shrunkLFC" %in% names(df)
    if (isTRUE(input$ixnVolcUseShrunk) && !"shrunkLFC" %in% names(df)) {
      showNotification(
        "Shrunken LFCs not available — enable 'Apply LFC shrinkage' and re-run the contrast. Showing unshrunken LFC.",
        type = "warning", duration = 5)
    }
    df$plot_lfc <- if (use_shrunk) df$shrunkLFC else df$log2FoldChange
    x_lab <- if (use_shrunk) expression(Shrunken~log[2]~fold~change~(contrast))
    else             expression(log[2]~fold~change~(contrast))
    
    top_genes <- head(df[df$significant == TRUE, ], input$ixnVolcTop)
    
    # Build title depending on mode
    mode <- input$ixnMode
    if (!is.null(mode) && mode == "pairwise") {
      plot_title <- paste0("Interaction: (", input$ixnNum1, " \u2212 ", input$ixnDen1,
                           ") \u2212 (", input$ixnNum2, " \u2212 ", input$ixnDen2, ")")
    } else {
      w <- get_custom_weights()
      non_zero <- w[w != 0]
      parts <- sapply(names(non_zero), function(g) {
        v <- non_zero[g]
        if (v == 1) g
        else if (v == -1) paste0("\u2212", g)
        else if (v > 0) paste0(round(v, 3), "\u00D7", g)
        else paste0("\u2212", round(abs(v), 3), "\u00D7", g)
      })
      plot_title <- paste0("Custom contrast: ", paste(parts, collapse = " + "))
    }
    
    ggplot(df, aes(x = plot_lfc, y = neg_log10_padj)) +
      geom_point(aes(colour = PlotColour), size = 1.5, alpha = 0.6) +
      colour_scale +
      geom_hline(yintercept = -log10(input$ixnPadj),
                 linetype = "dashed", colour = "steelblue") +
      {if (input$ixnLFC > 0) geom_vline(
        xintercept = c(-input$ixnLFC, input$ixnLFC),
        linetype = "dashed", colour = "steelblue"
      )} +
      ggrepel::geom_text_repel(
        data = top_genes,
        aes(label = GeneID), size = 3, max.overlaps = 20
      ) +
      guides(colour = guide_legend(nrow = 2)) +
      labs(
        x     = x_lab,
        y     = expression(-log[10]~adjusted~italic(p)),
        title = plot_title
      ) +
      theme_minimal(base_size = 13) +
      theme(legend.position = "top")
  })
  
  # --- Interaction simple-effect scatter (pairwise mode only) ---
  # Decomposes the interaction into its two simple effects (effect 1 on x,
  # effect 2 on y). Points off the dashed y=x diagonal indicate genotype x
  # condition interaction. Respects the same shrunken / top-N controls as the
  # volcano so the two plots stay in sync.
  output$ixnScatter <- renderPlot({
    req(ixnRes())
    req(input$ixnMode == "pairwise")
    req(input$ixnNum1, input$ixnDen1, input$ixnNum2, input$ixnDen2)
    
    df <- ixnRes()
    df <- df[which(df$significant), , drop = FALSE]
    validate(need(nrow(df) > 0,
                  "No significant interaction genes to plot. Try relaxing thresholds."))
    
    # Resolve which per-effect LFC columns to use (shrunken when toggle is on
    # and the columns are present; otherwise the unshrunken MLE).
    eff1_raw <- paste0("LFC_", input$ixnNum1, "_vs_", input$ixnDen1)
    eff2_raw <- paste0("LFC_", input$ixnNum2, "_vs_", input$ixnDen2)
    eff1_shr <- paste0(eff1_raw, "_shrunk")
    eff2_shr <- paste0(eff2_raw, "_shrunk")
    
    use_shrunk <- isTRUE(input$ixnVolcUseShrunk) &&
      all(c(eff1_shr, eff2_shr) %in% names(df))
    
    eff1_col <- if (use_shrunk) eff1_shr else eff1_raw
    eff2_col <- if (use_shrunk) eff2_shr else eff2_raw
    
    validate(need(all(c(eff1_col, eff2_col) %in% names(df)),
                  "Per-effect LFC columns not found for the current contrast."))
    
    df$x_eff <- df[[eff1_col]]
    df$y_eff <- df[[eff2_col]]
    df <- df[is.finite(df$x_eff) & is.finite(df$y_eff), , drop = FALSE]
    
    # Use the same colour mapping as the volcano for visual consistency
    pattern_colours <- c(
      "Both UP (magnitude differs)"    = "#E69F00",
      "Both DOWN (magnitude differs)"  = "#56B4E9",
      "Effect 1 UP / Effect 2 DOWN"    = "darkred",
      "Effect 1 DOWN / Effect 2 UP"    = "#009E73",
      "Near zero"                      = "#CC79A7"
    )
    present_levels <- intersect(names(pattern_colours), unique(df$Pattern))
    df$Pattern <- factor(df$Pattern, levels = present_levels)
    
    # Labels
    top_genes <- head(df[order(df$padj), ], input$ixnVolcTop)
    
    # Symmetric axis range so the diagonal reads cleanly
    rng <- range(c(df$x_eff, df$y_eff), na.rm = TRUE)
    lim <- c(-1, 1) * max(abs(rng))
    
    x_lab <- bquote(.(input$ixnNum1) - .(input$ixnDen1) ~ "(" * .(if (use_shrunk) "shrunken " else "") * log[2] * "FC)")
    y_lab <- bquote(.(input$ixnNum2) - .(input$ixnDen2) ~ "(" * .(if (use_shrunk) "shrunken " else "") * log[2] * "FC)")
    plot_title <- paste0("Interaction decomposition  (n = ", nrow(df),
                         " significant", if (use_shrunk) ", shrunken LFCs" else "", ")")
    
    ggplot(df, aes(x = x_eff, y = y_eff)) +
      geom_hline(yintercept = 0, colour = "grey85") +
      geom_vline(xintercept = 0, colour = "grey85") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                  colour = "grey55") +
      geom_point(aes(colour = Pattern), size = 2, alpha = 0.75) +
      scale_colour_manual(values = pattern_colours[present_levels],
                          name = "Pattern", drop = FALSE) +
      guides(colour = guide_legend(nrow = 2)) + 
      ggrepel::geom_text_repel(
        data = top_genes,
        aes(label = GeneID), size = 3, max.overlaps = 25,
        min.segment.length = 0
      ) +
      coord_fixed(xlim = lim, ylim = lim) +
      labs(x = x_lab, y = y_lab, title = plot_title,
           subtitle = "Dashed line: equal response in both contrasts. Distance from the diagonal is the interaction.") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "top",
            legend.text = element_text(size = 10),
            plot.subtitle = element_text(size = 11, colour = "grey30"))
  })
  
  # --- Interaction results table ---
  output$ixnTable <- DT::renderDataTable({
    req(ixnRes())
    df <- ixnRes()
    
    # Find the dynamically-named individual LFC columns
    lfc_cols <- grep("^LFC_", names(df), value = TRUE)
    fmt_cols <- intersect(
      c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", lfc_cols),
      names(df)
    )
    
    DT::datatable(
      df,
      options  = list(pageLength = 15, scrollX = TRUE,
                      order = list(list(which(names(df) == "padj") - 1, "asc"))),
      rownames = FALSE,
      filter   = "top"
    ) %>%
      DT::formatSignif(columns = fmt_cols, digits = 4)
  })
  
  # --- Download interaction results ---
  output$dl_ixn <- downloadHandler(
    filename = function() {
      mode <- input$ixnMode
      if (!is.null(mode) && mode == "pairwise") {
        paste0("interaction_", input$ixnNum1, "-", input$ixnDen1,
               "_vs_", input$ixnNum2, "-", input$ixnDen2,
               "_", Sys.Date(), ".csv")
      } else {
        paste0("custom_contrast_", Sys.Date(), ".csv")
      }
    },
    content = function(file) {
      req(ixnRes())
      readr::write_csv(ixnRes(), file)
    }
  )
  
  # ============================================================
  ####----END Compare Contrasts----####
  # ============================================================
  
  output$analysisReady <- reactive({ !is.null(analysisResults()) })
  outputOptions(output, "analysisReady", suspendWhenHidden = FALSE)
  outputOptions(output, "heatmapPlot", suspendWhenHidden = FALSE)
  outputOptions(output, "pcaPlot", suspendWhenHidden = FALSE)
  outputOptions(output, "elbowPlot", suspendWhenHidden = FALSE)
  outputOptions(output, "volcanoPlot", suspendWhenHidden = FALSE)
  outputOptions(output, "deTable", suspendWhenHidden = FALSE)
  outputOptions(output, "geneBoxplot", suspendWhenHidden = TRUE)
  outputOptions(output, "GOBarplot", suspendWhenHidden = FALSE)
  outputOptions(output, "gseaEnrichPlot", suspendWhenHidden = FALSE)
  
}


# Run the application 
shinyApp(ui = ui, server = server)