\name{MMLReadPartitions}
\alias{MMLReadPartitions}
\alias{MMLDiskPartitions}
\alias{dim.MMLDiskPartitions}
\alias{dimnames.MMLDiskPartitions}
\alias{print.MMLDiskPartitions}
\alias{[.MMLDiskPartitions}
\title{Read selected MML partitions from memory or disk}
\usage{
MMLReadPartitions(x, partitions = NULL, cells = NULL, ..., raw = FALSE,
                  memory_limit_mb = Inf)
}
\arguments{
\item{x}{A Seurat object with MML results, the list returned by
\code{\link{MMLResults}}, or its \code{partitions} table or disk reference.}
\item{partitions}{Partition names such as \code{c("P3", "P1")}, one-based
positions among partition columns, or a logical selector. Position 1
selects the first partition. The \code{cell} column is included automatically.
The default \code{NULL} requests all partitions.}
\item{cells}{Cell names, one-based row numbers, or a logical selector.
The default keeps all cells in the result's cell order.}
\item{...}{Reserved for future options.}
\item{memory_limit_mb}{Optional process budget in MiB for materializing disk
columns, independent of the budget used to compute them. A finite value also
checks small reads. Large disk reads check visible OS and vector heap limits.
The check estimates required space before reading.}
\item{raw}{Use the raw optimizer table, when it was retained. With
\code{raw = TRUE}, pass a Seurat object or the full result list.}
}
\description{
Extract selected membership columns from a regular result table or a local
disk reference. Only the requested partition columns are read into memory.
When a subset of cells is requested, each selected column is read in full
before selecting those rows.
}
\details{
A disk reference stores the absolute path to the membership file.
Keep that file when saving the result as an R object. The reader checks the
expected file size and verifies the checksum of each requested column.
An absent, truncated or mismatched column results in an error.

Use \code{dim}, \code{rownames} and \code{colnames} to inspect a disk
reference without loading labels. Bracket indexing includes the \code{cell}
column at position 1, as it does in the ordinary data frame. Use partition
names to avoid any difference between column and partition numbers.
Disk references accept exact names and finite integer indices.
Use \code{drop = FALSE} to keep a single selected column as a table.

Requesting every partition can require substantial memory.
For large paths, read small batches by name or number.
}
\value{
A data frame with the cell identifier column \code{cell} followed by the
requested integer membership columns in the requested order.
Cells outside the analyzed graph have missing labels.
}
\examples{
tab <- data.frame(cell = c("a", "b", "c"), P1 = c(1L, 1L, 1L),
                  P2 = c(1L, 1L, 2L), row.names = c("a", "b", "c"))
MMLReadPartitions(tab, "P2", c("c", "a"))
MMLReadPartitions(tab, 1:2)
}
\seealso{\code{\link{EnumerateLouvain}}, \code{\link{MMLResults}}}
