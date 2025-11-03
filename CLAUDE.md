# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

QUICK (Query Unified Interface for Compound Knowledge) is a Shiny-based web application for analyzing small molecule compounds from the CBT Mechanism of Action (MOA) library. The application maps compound-target-pathway relationships to identify biological pathways and gene targets affected by screening compounds.

## Core Concepts

### Data Model

The application uses S4 classes to represent relationships between compounds, gene targets, and biological pathways:

- **CompoundTargetsPaths (CTP)**: Links compound IDs (SJNs) to their gene targets and affected pathways
- **PathsTargets (TP)**: Maps biological pathways to their constituent gene targets

### Network Architecture

The application builds interactive network graphs where:
- Genes are represented as nodes (colored #8DD3C7 - light blue)
- Pathways are represented as nodes (colored #FFFFB3 - light yellow)
- Edges represent relationships between compounds/genes/pathways

## Application Versions

### QUICK (Production)
Location: `QUICK/app.R` and `QUICK/QUICK_app_v2.R`

Primary production application with two query modes:
1. Compound ID Query: Input compound IDs (SJNs) to discover affected pathways
2. Pathway ID Query: Input pathway IDs (KEGG/HALLMARK) to find targeting compounds

`QUICK_app_v2.R` adds:
- Reset buttons for clearing inputs
- Enhanced node type information with `node_types_full.rds`
- Target scoring data via `gene_compound_target_scores.rds` and `gene_compound_strengths.rds`

### Beta_version
Location: `Beta_version/app.R`

Earlier implementation with single-tab interface for compound queries only.

### ShinyTests
Location: `ShinyTests/`

Experimental code for network visualization testing. Not production code.

## Running the Application

### Prerequisites
The application requires these R packages:
```r
library(shiny)
library(tidyverse)
library(visNetwork)
library(shinyjs)  # only for QUICK_app_v2.R
```

### Launch Commands

Run from the QUICK directory:
```bash
cd QUICK
R -e "shiny::runApp('app.R')"
```

Or for the v2 version:
```bash
cd QUICK
R -e "shiny::runApp('QUICK_app_v2.R')"
```

Within R/RStudio:
```r
setwd("QUICK")
shiny::runApp("app.R")
```

## Data Files

All Shiny applications depend on pre-processed RDS files:

### Core Data Files
- `SJ_CTP_list.rds`: List of CompoundTargetsPaths S4 objects, keyed by compound IDs
- `PathsTargets_list.rds` (loaded as `TP_list`): List of PathsTargets S4 objects, keyed by pathway IDs
- `node_types.rds`: Lookup table mapping node names to types (gene/pathway)
- `node_types_full.rds`: Extended node type information (v2 only)

### Scoring Data (v2 only)
- `gene_compound_strengths.rds`: Activity strength scores for gene-compound pairs
- `gene_compound_target_scores.rds`: Target confidence scores

### Source Data
Location: `data/`
- `SJ_MOAset_full_20220906.txt`: Full MOA compound dataset with gene targets, MOA info, pubmed IDs
- `Hallmarks_KEGG_v2022.1.Hs.symbols_vs_Targeted_Compounds.txt`: Pathway-compound mappings
- `MOA_BOX_novartis.txt`: Novartis MOA reference data

## Key Functions

Defined in `CTP_helpers.R`:

### S4 Class Definitions
```r
CompoundTargetsPaths: compound_description, genes, pathways, chemical_id, MOA_info
PathsTargets: Pathway, Description, targets
```

### Edge List Extraction
```r
get_CompoundTargetsPaths_edgelist(CTP_object)
# Returns data.frame with edge1 (gene) and edge2 (pathway) columns

get_PathsTargets_edgelist(TP_object)
# Returns data.frame with edge1 (pathway) and edge2 (gene) columns
```

### Node Extraction
```r
nodes_from_edge_list(edgelist)
# Returns unique vector of all nodes from an edge list
```

### Gene-Compound Relationships
```r
get_gene_compound_edges(S4_object)
# Returns edge list connecting genes to compound IDs
```

## Application Flow

### Compound ID Query (Tab 1)
1. User uploads `.txt` file or pastes compound IDs (format: SJ followed by digits)
2. IDs filtered with regex: `^SJ\\d+`
3. CTP objects retrieved from `SJ_CTP_list[SJN_ids]`
4. Edge lists generated and combined across all compounds
5. Nodes extracted and joined with type information
6. Network visualized with visNetwork
7. Pathway list displayed and downloadable

### Pathway ID Query (Tab 2)
1. User uploads `.txt` file or pastes pathway IDs (KEGG/HALLMARK format)
2. TP objects retrieved from `TP_list[KEGG_paths]`
3. Edge lists generated and combined across pathways
4. Nodes extracted and joined with type information
5. Network visualized with visNetwork
6. Gene target list displayed and downloadable

## Input Formats

### Compound IDs
Text file or pasted input with one compound ID per line:
```
SJ000285373
SJ000285902
SJ000870449
```

### Pathway IDs
Text file or pasted input with one pathway ID per line (KEGG or HALLMARK notation):
```
hsa04110
HALLMARK_APOPTOSIS
hsa05200
```

## Network Visualization

Uses `visNetwork` library to create interactive graphs:
- Nodes: genes (cyan) and pathways (yellow)
- Edges: relationships between entities
- Interactive: zoom, pan, node selection
- Legend: shows node type groupings

## Code Patterns

### Reactive Event Pattern
All submit buttons use `observeEvent()` to trigger analysis:
```r
observeEvent(input$compound_id_submit_btn, {
  # Read file or text input
  # Parse and validate IDs
  # Generate network data
  # Render outputs
})
```

### Data Processing Pipeline
1. Read/parse input
2. Retrieve S4 objects from lists
3. Extract edge lists with helper functions
4. Combine edge lists across multiple objects
5. Extract unique nodes
6. Join with type/color information
7. Render network and text outputs

### Color Scheme
```r
case_when(
  type == 'gene' ~ '#8DD3C7',     # Cyan
  type == 'pathway' ~ '#FFFFB3'   # Yellow
)
```

## Development Notes

- The application assumes all RDS files are present in the working directory
- Compound IDs must follow SJN format (SJ + digits)
- Edge lists use consistent column names: `edge1` and `edge2`
- All network graphs sized at 1000px height for consistency
- File downloads use newline-separated format for easy downstream processing
- V2 includes shinyjs for input reset functionality
