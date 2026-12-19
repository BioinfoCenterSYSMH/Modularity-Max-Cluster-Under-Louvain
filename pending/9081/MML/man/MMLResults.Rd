\name{MMLResults}
\alias{MMLResults}
\title{Read MML results from a Seurat object}
\usage{MMLResults(object)}
\arguments{
\item{object}{A Seurat object with results saved by MML or its predecessor.}
}
\description{Reads the results stored by \code{\link{EnumerateLouvain}}.
The same accessor works with objects saved before the package was renamed.}
\value{The stored result list, including the partitions, resolution intervals,
scores and recommendation.}
\examples{
ten <- VerifyLouvainExample("ten_cells")
MMLResults(ten)$recommendation
}
