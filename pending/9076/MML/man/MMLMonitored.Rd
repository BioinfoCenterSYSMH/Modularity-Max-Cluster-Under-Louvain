\name{MMLMonitored}
\alias{MMLMonitored}
\title{Journal a complete Simple enumeration}
\usage{MMLMonitored(object, progress_dir, ..., save_result = FALSE)}
\arguments{
\item{object}{A Seurat object with a graph.}
\item{progress_dir}{An unused directory name.}
\item{...}{Arguments to EnumerateLouvain.}
\item{save_result}{Also save the returned object in the new directory.}
}
\value{The same clustered object as EnumerateLouvain.}
\description{Enable a batched native interval journal. Use the accompanying Python progress reader while the call is running.}
