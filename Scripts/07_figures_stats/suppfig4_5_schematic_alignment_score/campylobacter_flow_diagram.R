library(ggplot2)
library(ggtext)

# install.packages("ggtext") if needed

# ── Colour palette ────────────────────────────────────────────────────────────
col_input    <- "#E8EEF4"
col_step     <- "#D6E4F0"
col_mags     <- "#D5E8D4"
col_jejuni   <- "#FCE4D6"
col_assembly <- "#EDE7F6"
col_outcome  <- "#FFF9C4"
col_border   <- "grey45"
col_map      <- "#4a9e6b"
col_unmap    <- "#c0623a"

# ── Canvas: xlim(0,14) × ylim(3,22.5) ────────────────────────────────────────
# Strategy A centred at x=3   (left half:  x 0.5–5.8)
# Strategy B centred at x=11  (right half: x 8.0–13.5)
# Downstream chain centred at x=7
# Gap between branches x=5.8–8.0 (≈30 mm) — used for Wilcoxon note

p <- ggplot() +
  xlim(0, 14) + ylim(3, 22.5) +

  # ════════════════════════════════════════════════════════════════
  # INPUT BOX
  # ════════════════════════════════════════════════════════════════
  annotate("rect", xmin=4.5, xmax=9.5, ymin=20.4, ymax=21.6,
           fill=col_input, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=7, y=21.18,
           label="**Host-filtered paired-end reads**",
           size=2.8, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=7, y=20.68,
           label="All samples (*n* = 198)",
           size=2.3, fill=NA, label.colour=NA, colour="grey40", hjust=0.5) +

  # Input → horizontal split
  annotate("segment", x=7,  xend=7,  y=20.4, yend=20.05,
           colour=col_border, linewidth=0.45) +
  annotate("segment", x=3, xend=11, y=20.05, yend=20.05,
           colour=col_border, linewidth=0.45) +
  annotate("segment", x=3,  xend=3,  y=20.05, yend=19.5,
           colour=col_border, linewidth=0.45,
           arrow=arrow(length=unit(0.18,"cm"), type="closed")) +
  annotate("segment", x=11, xend=11, y=20.05, yend=19.5,
           colour=col_border, linewidth=0.45,
           arrow=arrow(length=unit(0.18,"cm"), type="closed")) +

  # Strategy labels (between split line and box tops)
  annotate("text", x=3,  y=20.22, label="Strategy A",
           size=2.35, colour="grey15", hjust=0.5, fontface="bold") +
  annotate("text", x=11, y=20.22, label="Strategy B",
           size=2.35, colour="grey15", hjust=0.5, fontface="bold") +

  # ════════════════════════════════════════════════════════════════
  # STRATEGY A — STEP 1
  # ════════════════════════════════════════════════════════════════
  annotate("rect", xmin=0.5, xmax=5.5, ymin=18.1, ymax=19.5,
           fill=col_step, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=3, y=19.17,
           label="**Step 1: Map to MAG index**",
           size=2.5, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=3, y=18.72,
           label="*C. infans* + *C.* sp900539255",
           size=2.2, fill=NA, label.colour=NA, colour="grey25", hjust=0.5) +
  annotate("richtext", x=3, y=18.28,
           label="Bowtie2 --sensitive | --minins 200 --maxins 800",
           size=1.9, fill=NA, label.colour=NA, colour="grey50", hjust=0.5) +

  # Step 1 split arrows
  annotate("segment", x=3,   xend=3,   y=18.1, yend=17.65,
           colour=col_border, linewidth=0.4) +
  annotate("segment", x=1.5, xend=4.5, y=17.65, yend=17.65,
           colour=col_border, linewidth=0.4) +
  annotate("segment", x=1.5, xend=1.5, y=17.65, yend=17.2,
           colour=col_map,   linewidth=0.5,
           arrow=arrow(length=unit(0.16,"cm"), type="closed")) +
  annotate("segment", x=4.5, xend=4.5, y=17.65, yend=17.2,
           colour=col_unmap, linewidth=0.5,
           arrow=arrow(length=unit(0.16,"cm"), type="closed")) +
  annotate("text", x=1.5, y=17.8,  label="MAPPED",
           size=1.85, colour=col_map,   fontface="bold", hjust=0.5) +
  annotate("text", x=4.5, y=17.8, label="UNMAPPED",
           size=1.85, colour=col_unmap, fontface="bold", hjust=0.5) +

  # ── A: MAG output ──────────────────────────────────────────────
  annotate("rect", xmin=0.3, xmax=2.8, ymin=15.4, ymax=17.2,
           fill=col_mags, colour=col_map, linewidth=0.4) +
  annotate("richtext", x=1.55, y=16.9,
           label="Reads mapped to<br>*C. infans* / sp900539255",
           size=2.0, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=1.55, y=16.2,
           label="Mean AS: −7 to −46<br>(high-abundance samples)",
           size=1.9, fill=NA, label.colour=NA, colour="#2d6a4f", hjust=0.5) +
  annotate("richtext", x=1.55, y=15.62,
           label="Retained in BAM",
           size=1.85, fill=NA, label.colour=NA, colour="grey42", hjust=0.5) +

  # ── A: Step 2 ──────────────────────────────────────────────────
  annotate("rect", xmin=3.2, xmax=5.8, ymin=15.4, ymax=17.2,
           fill=col_step, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=4.5, y=16.85,
           label="**Step 2: Remap to**<br>***C. jejuni*** **reference**",
           size=2.15, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=4.5, y=16.18,
           label="GCA_000009085.1",
           size=2.0,  fill=NA, label.colour=NA, colour="grey40", hjust=0.5) +
  annotate("richtext", x=4.5, y=15.65,
           label="Bowtie2 --sensitive",
           size=1.85, fill=NA, label.colour=NA, colour="grey52", hjust=0.5) +

  # Step 2 → jejuni seq
  annotate("segment", x=4.5, xend=4.5, y=15.4, yend=14.75,
           colour=col_unmap, linewidth=0.5,
           arrow=arrow(length=unit(0.16,"cm"), type="closed")) +

  # ── A: C. jejuni sequential output ─────────────────────────────
  annotate("rect", xmin=3.2, xmax=5.8, ymin=13.05, ymax=14.75,
           fill=col_jejuni, colour=col_unmap, linewidth=0.4) +
  annotate("richtext", x=4.5, y=14.42,
           label="Reads mapped to *C. jejuni*<br>(sequential strategy)",
           size=2.0, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=4.5, y=13.85,
           label="10,170 reads<br>(92% reduction)",
           size=1.9, fill=NA, label.colour=NA, colour=col_unmap, hjust=0.5) +
  annotate("richtext", x=4.5, y=13.28,
           label="Mean AS: −50 to −106",
           size=1.85, fill=NA, label.colour=NA, colour="#8b3a1f", hjust=0.5) +

  # ════════════════════════════════════════════════════════════════
  # STRATEGY B — COMPETITIVE MAPPING
  # ════════════════════════════════════════════════════════════════
  annotate("rect", xmin=8.0, xmax=13.5, ymin=18.1, ymax=19.5,
           fill=col_step, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=10.75, y=19.17,
           label="**Competitive mapping**",
           size=2.5, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=10.75, y=18.72,
           label="Combined index: *C. infans* + *C.* sp900539255 + *C. jejuni*",
           size=2.1, fill=NA, label.colour=NA, colour="grey25", hjust=0.5) +
  annotate("richtext", x=10.75, y=18.28,
           label="Single Bowtie2 pass — best-score assignment",
           size=1.9, fill=NA, label.colour=NA, colour="grey50", hjust=0.5) +

  # Strategy B split arrows
  annotate("segment", x=10.75, xend=10.75, y=18.1, yend=17.65,
           colour=col_border, linewidth=0.4) +
  annotate("segment", x=9.25,  xend=12.25, y=17.65, yend=17.65,
           colour=col_border, linewidth=0.4) +
  annotate("segment", x=9.25,  xend=9.25,  y=17.65, yend=17.2,
           colour=col_map,   linewidth=0.5,
           arrow=arrow(length=unit(0.16,"cm"), type="closed")) +
  annotate("segment", x=12.25, xend=12.25, y=17.65, yend=17.2,
           colour=col_unmap, linewidth=0.5,
           arrow=arrow(length=unit(0.16,"cm"), type="closed")) +
  annotate("text", x=9.25,  y=17.8, label="MAPPED",
           size=1.85, colour=col_map,   fontface="bold", hjust=0.5) +
  annotate("text", x=12.25, y=17.8, label="MAPPED",
           size=1.85, colour=col_unmap, fontface="bold", hjust=0.5) +

  # ── B: MAG output ──────────────────────────────────────────────
  annotate("rect", xmin=8.0, xmax=10.5, ymin=15.4, ymax=17.2,
           fill=col_mags, colour=col_map, linewidth=0.4) +
  annotate("richtext", x=9.25, y=16.9,
           label="Best match:<br>*C. infans* / sp900539255",
           size=2.0, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=9.25, y=16.2,
           label="Mean AS: −7 to −46<br>(high-abundance samples)",
           size=1.9, fill=NA, label.colour=NA, colour="#2d6a4f", hjust=0.5) +
  annotate("richtext", x=9.25, y=15.62,
           label="Retained in BAM",
           size=1.85, fill=NA, label.colour=NA, colour="grey42", hjust=0.5) +

  # ── B: C. jejuni competitive output ────────────────────────────
  annotate("rect", xmin=11.0, xmax=13.5, ymin=15.4, ymax=17.2,
           fill=col_jejuni, colour=col_unmap, linewidth=0.4) +
  annotate("richtext", x=12.25, y=16.9,
           label="Best match:<br>*C. jejuni*",
           size=2.0, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=12.25, y=16.2,
           label="7,606 reads<br>(94% reduction)",
           size=1.9, fill=NA, label.colour=NA, colour=col_unmap, hjust=0.5) +
  annotate("richtext", x=12.25, y=15.62,
           label="Mean AS: −50 to −106",
           size=1.85, fill=NA, label.colour=NA, colour="#8b3a1f", hjust=0.5) +

  # ════════════════════════════════════════════════════════════════
  # WILCOXON NOTE — in the gap between branches (x 5.8–8.0)
  # centred at x=6.9, y=16.3  (same height as output boxes)
  # ════════════════════════════════════════════════════════════════
  annotate("richtext", x=6.9, y=16.3,
           label="*p* < 0.001<br>(Wilcoxon)",
           size=1.9, hjust=0.5, vjust=0.5,
           fill="#f7f7f7", label.colour="grey62", colour="grey30",
           label.size=0.3, label.padding=unit(0.2,"lines")) +

  # ════════════════════════════════════════════════════════════════
  # ARROW: C. jejuni sequential → MEGAHIT (elbow)
  # Down from x=4.5 y=13.05, right to x=7, then down to MEGAHIT
  # ════════════════════════════════════════════════════════════════
  annotate("segment", x=4.5, xend=4.5, y=13.05, yend=12.5,
           colour=col_unmap, linewidth=0.45) +
  annotate("segment", x=4.5, xend=7,   y=12.5,  yend=12.5,
           colour=col_unmap, linewidth=0.45) +
  annotate("segment", x=7,   xend=7,   y=12.5,  yend=11.95,
           colour=col_unmap, linewidth=0.45,
           arrow=arrow(length=unit(0.18,"cm"), type="closed")) +

  # ════════════════════════════════════════════════════════════════
  # MEGAHIT
  # ════════════════════════════════════════════════════════════════
  annotate("rect", xmin=3.5, xmax=10.5, ymin=10.45, ymax=11.95,
           fill=col_assembly, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=7, y=11.5,
           label="**De novo assembly** (MEGAHIT v1.2.9)",
           size=2.5, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=7, y=10.9,
           label="Reads unmapped from *C. infans*/sp900539255<br>that mapped to *C. jejuni* — assembled into contigs",
           size=2.1, fill=NA, label.colour=NA, colour="grey35", hjust=0.5) +

  # MEGAHIT → BLASTn
  annotate("segment", x=7, xend=7, y=10.45, yend=9.8,
           colour=col_border, linewidth=0.5,
           arrow=arrow(length=unit(0.18,"cm"), type="closed")) +

  # ════════════════════════════════════════════════════════════════
  # BLASTn
  # ════════════════════════════════════════════════════════════════
  annotate("rect", xmin=3.5, xmax=10.5, ymin=8.3, ymax=9.8,
           fill=col_assembly, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=7, y=9.32,
           label="**BLASTn** (v2.16.0)",
           size=2.5, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=7, y=8.72,
           label="NCBI nt (RefSeq BLASTDB/2025-08)",
           size=2.1, fill=NA, label.colour=NA, colour="grey35", hjust=0.5) +

  # BLASTn → Taxonomic
  annotate("segment", x=7, xend=7, y=8.3, yend=7.65,
           colour=col_border, linewidth=0.5,
           arrow=arrow(length=unit(0.18,"cm"), type="closed")) +

  # ════════════════════════════════════════════════════════════════
  # TAXONOMIC VALIDATION
  # ════════════════════════════════════════════════════════════════
  annotate("rect", xmin=3.5, xmax=10.5, ymin=5.65, ymax=7.65,
           fill=col_outcome, colour=col_border, linewidth=0.4) +
  annotate("richtext", x=7, y=7.22,
           label="**Taxonomic validation of contigs**",
           size=2.5, fill=NA, label.colour=NA, colour="grey10", hjust=0.5) +
  annotate("richtext", x=7, y=6.68,
           label="Mean contig identity: 96% to *C. jejuni*",
           size=2.2, fill=NA, label.colour=NA, colour="grey28", hjust=0.5) +
  annotate("richtext", x=7, y=6.18,
           label="23S rRNA: 95.11% nucleotide identity",
           size=2.2, fill=NA, label.colour=NA, colour="grey28", hjust=0.5) +
  annotate("richtext", x=7, y=5.9,
           label="\u2192 Distinct *Campylobacter* sp. (not *C. jejuni*)",
           size=2.1, fill=NA, label.colour=NA, colour="grey28", hjust=0.5) +

  theme_void() +
  theme(
    plot.background = element_rect(fill="white", colour=NA),
    plot.margin = margin(8, 8, 8, 8, "mm")
  )

# ════════════════════════════════════════════════════════════════
# EXPORT
# ════════════════════════════════════════════════════════════════
ggsave("campylobacter_flow_diagram.pdf",
       plot=p, device="pdf", width=183, height=245, units="mm")

ggsave("campylobacter_flow_diagram.tiff",
       plot=p, device="tiff", width=183, height=245, units="mm",
       dpi=300, compression="lzw")

message("Flow diagram saved: PDF (editable) and TIFF (300 dpi)")
