\name{MMLResume}
\alias{MMLResume}
\alias{MMLPause}
\alias{MMLCheckpointStatus}
\alias{MMLCheckpointStart}
\title{Restart a deterministic Simple Louvain path with a different worker count}
\usage{
MMLCheckpointStart(graph, checkpoint_dir, workers=NULL, max_clusters=101,
  r_min=0, r_max=Inf, split_points="auto", parts=64L, cells=NULL, stop_after=Inf,
  memory_limit_mb=Inf, storage=c("auto","memory","disk"), output_dir=NULL,
  tile_mb=Inf)
MMLResume(checkpoint_dir, workers=NULL, stop_after=Inf, memory_limit_mb=Inf,
  storage=c("auto","memory","disk"), output_dir=NULL, tile_mb=Inf)
MMLPause(checkpoint_dir)
MMLCheckpointStatus(checkpoint_dir)
}
\arguments{
\item{graph}{An encoded triangle list with n, i, j, type (or types), values, overlap and k. For Seurat use EnumerateLouvain.}
\item{checkpoint_dir}{A private durable directory on a filesystem supporting process locks and atomic same-volume renames.}
\item{workers}{Native threads for this invocation. Can change at restart within the allocated cores.}
\item{max_clusters}{Maximum number of groups. Inf retains all.}
\item{r_min,r_max}{Inclusive requested resolution bounds. Exact fractions are accepted as strings.}
\item{split_points}{Exact interior checkpoint boundaries or "auto".}
\item{parts}{Target number of durable intervals with automatic planning.}
\item{cells}{Ordered cell names. Defaults to vertex numbers.}
\item{stop_after}{Return after committing this many new intervals, or complete with Inf.}
\item{memory_limit_mb}{Total process RSS budget in MiB, or a function taking
no arguments and returning the current budget. The default uses the available
system and R resources.}
\item{storage}{Use the estimated headroom to select the output format,
assemble an in-memory list of membership columns, or write a disk reference.
This option can change at restart.}
\item{output_dir}{Parent directory for disk output. Choose a durable location
to keep the result after the current R session.}
\item{tile_mb}{Requested allowance in MiB for the results of each active
interval. Available memory can impose a smaller limit.}
}
\value{A native column-oriented path including membership, intervals, scores and recommendation, or a checkpoint status on pause. MMLPause returns a logical value. Status reports committed intervals, whose costs can differ.
With disk output, \code{membership} is an \code{MMLDiskPartitions} reference.
Use \code{MMLReadPartitions(result$membership, 1L)} to read the first partition
when one exists. The result index is saved as \file{raw-index.rds} in
\code{disk_dir}. Keep its associated \file{membership.bin} at the recorded path.}
\details{MMLPause requests a stop at the next completed tile. A process killed mid-tile repeats that tile at restart. Only one writer may use a directory. Use a fresh directory for a changed input, range or algorithm. Output assembly can be repeated from tiles. Protect the directory against filesystem failure and simultaneous changes by other software. To attach a completed path to the original Seurat object, repeat the initiating EnumerateLouvain call with the same checkpoint directory.

Workers are reassessed at tile boundaries. A memory warning from the native
scanner can trigger another attempt with fewer workers. The tile boundaries
are fixed by the original checkpoint header. If a single saved interval is too
large, increase the available memory or plan smaller intervals in a fresh
directory. An assembly failure preserves already committed intervals. A later
call to \code{MMLResume} can use a different budget or output format.
Memory checks are estimates and periodic observations, not reservations.}
\description{Save completed exact resolution intervals, resume the remaining intervals in a new process, and choose the number of native workers for the new allocation.}
\seealso{\code{\link{MMLReadPartitions}}, \code{\link{MMLMemoryPlan}}}
