\name{MMLResume}
\alias{MMLResume}
\alias{MMLPause}
\alias{MMLCheckpointStatus}
\alias{MMLCheckpointStart}
\title{Restart a deterministic Simple Louvain path with a different worker count}
\usage{
MMLCheckpointStart(graph, checkpoint_dir, workers=NULL, max_clusters=101,
  r_min=0, r_max=Inf, split_points="auto", parts=64L, cells=NULL, stop_after=Inf)
MMLResume(checkpoint_dir, workers=NULL, stop_after=Inf)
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
}
\value{A native column-oriented path including membership, intervals, scores and recommendation, or a checkpoint status on pause. MMLPause returns a logical value. Status reports committed intervals, whose costs can differ.}
\details{MMLPause requests a stop at the next completed tile. A process killed mid-tile repeats that tile at restart. Only one writer may use a directory. Use a fresh directory for a changed input, range or algorithm. Output assembly can be repeated from tiles. Protect the directory against filesystem failure and simultaneous changes by other software. To attach a completed path to the original Seurat object, repeat the initiating EnumerateLouvain call with the same checkpoint directory.}
\description{Save completed exact resolution intervals, resume the remaining intervals in a new process, and choose the number of native workers for the new allocation.}
