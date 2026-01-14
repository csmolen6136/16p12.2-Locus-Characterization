library(SVbyEye)
library(dplyr)

# Filter self alignments using SVbyEye
args <- commandArgs(trailingOnly=T)

PAF=args[1]
FILTERED_PAF=args[2]
OUTPUT_BED <- args[3]

# Load PAF file
paf.table <- readPaf(paf.file=PAF,
						include.paf.tags=T, 
						restrict.paf.tags='cg')

# Filter PAF
paf.filtered <- filterPaf(paf.table=paf.table,
							min.mapq=0,
							is.selfaln=T,
							min.align.len=10000,
							min.selfaln.dist=20000)

# Save filtered alignments
pafdf <- data.frame(paf.filtered)
pafdf <- pafdf[, c('q.name', 'q.len', 'q.start', 'q.end', 'strand',
				't.name', 't.len', 't.start', 't.end',
				'n.match', 'aln.len', 'mapq')]
pafdf <- pafdf %>% arrange(q.start, q.end)
write.table(pafdf, FILTERED_PAF, sep='\t', row.names=F, col.names=F, quote=F)

# Flatten alignments
df <- pafdf[, c('q.name', 'q.start', 'q.end')]
df2 <- pafdf[, c('t.name', 't.start', 't.end')]
colnames(df2) <- c('q.name', 'q.start', 'q.end')

df <- rbind(df, df2)
df <- df %>% arrange(q.start, q.end)

# Collapse alignments into ranges, collapsing gaps < 125kbp
gap=125000
df$num_SDs <- 1

repeat {
	# Shift data
	df <- df %>%
		mutate(
			start_shift = lead(q.start),
			end_shift   = lead(q.end)
			)

	# Define overlaps
	df <- df %>%
		mutate(
			overlap = (start_shift - gap) <= q.end,
			overlap = ifelse(is.na(overlap), FALSE, overlap),
			is_overlapped = lag(overlap, default = FALSE)
			)

	# Check if overlaps still exist
	if (sum(df$overlap, na.rm = TRUE) == 0) {
		break
		}

	# Resolve overlaps
	df <- df %>%
		mutate(
			q.start = ifelse(overlap, pmin(q.start, start_shift, na.rm = TRUE), q.start),
			q.end   = ifelse(overlap, pmax(q.end, end_shift, na.rm = TRUE), q.end),
			num_SDs = ifelse(overlap, num_SDs + 1, num_SDs)
			)

	# Drop unneeded rows
	df <- df %>%
		filter(!(is_overlapped & !overlap))

}

# Assign names
df <- df %>% arrange(q.start, q.end)
df$name <- paste0("BP", seq_len(nrow(df)))

# Save BED file of SD coordinates
bed <- df[, c('q.name', 'q.start', 'q.end', 'name')]
write.table(bed, OUTPUT_BED, sep='\t', row.names=F, col.names=F, quote=F)
