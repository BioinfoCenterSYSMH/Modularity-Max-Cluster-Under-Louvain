\name{MMLContinuousResearch}
\alias{MMLContinuousResearch}
\title{Experimental continuous decision certificates for deterministic Simple Louvain}
\usage{
MMLContinuousResearch(input, lower="0", upper="Inf",
  include_upper=upper!="Inf", control=list())
}
\arguments{
\item{input}{A prepared graph list containing n, one-based i and j, type (or types), values, overlap and k, in the native MML triangle format.}
\item{lower,upper}{Exact nonnegative resolution strings. The upper end may be Inf.}
\item{include_upper}{Include the finite upper endpoint. The lower endpoint is included.}
\item{control}{A named list. band (finite-domain competitor screening), rows, blocks, checkpoint and coarse each control an independent reuse method. enabled=0 selects the stable algorithm. chunk sets block size. rich_nodes bounds the rows per level offered detailed certificates; other rows use exact comparisons on the current reachable interval. cuts and workers optionally partition the window into independent jobs. entries, visits and charts bound experimental work per shard. audit and ledger enable costly research diagnostics.}
}
\value{A list with path (membership, scores, recommendation and intervals), shards, timing and fallback reason. All four tables are recomputed by the stable algorithm if one experimental shard declines the window.}
\description{Calculates the validity interval of each selected action and intersects it with the reachable upstream interval. This separate research entry preserves the ordinary MML interface.}
