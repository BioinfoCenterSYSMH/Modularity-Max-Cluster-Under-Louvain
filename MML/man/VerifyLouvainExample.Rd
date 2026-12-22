\name{VerifyLouvainExample}
\alias{VerifyLouvainExample}
\title{Reproduce a bundled resolution-path example}
\usage{
VerifyLouvainExample(dataset = c("ten_cells", "hesc"))
}
\arguments{
\item{dataset}{A ten-cell demonstration or a 498-cell human embryonic stem cell
differentiation dataset from GEO accession GSE85066.}
}
\description{Reconstructs a stored, cell-ordered Jaccard shared-nearest-neighbor
graph and calls \code{\link{EnumerateLouvain}} with \code{max_clusters = Inf}
on a new Seurat object to reproduce the full reference path. Checks
every partition, exact interval, exact modularity score, maximum flag and
recommended resolution against reference results. Also computes the winning
partition's modularity directly from the edges. For HESC, computes the
adjusted Rand index (ARI) of every partition against the nine reference
classes.}
\details{The assay consists of one placeholder feature. The graph and cell
order are sufficient for reproducing the clustering. The example input and
expected results are separate files and are installed with the package.
The ten-cell graph uses k = 3 and HESC uses k = 20.

For HESC, the messages identify the partition with the highest classical
modularity (P6) and report its ARI. They also show which partition agrees
most closely with the reference classes by ARI (P8). Both ARI values are
checked against the published example. The reference labels are used only
for this comparison and do not affect the recommendation.}
\value{Invisibly returns the verified Seurat object. Use
\code{\link{MMLResults}(object)} to inspect the
outputs. The HESC object has a \code{reference_annotation} metadata column.}
\examples{
ten <- VerifyLouvainExample("ten_cells")
\donttest{
hesc <- VerifyLouvainExample("hesc")
}
}
