\name{MMLMemoryPlan}
\alias{MMLMemoryPlan}
\title{Choose a memory plan for an MML enumeration}
\usage{
MMLMemoryPlan(object, graph = NULL, workers = NULL,
              louvain_engine = c("simple", "seurat"), memory_limit_mb = Inf,
              storage = c("auto", "memory", "disk"), tile_mb = Inf, history = NULL,
              r_max = Inf)
}
\arguments{
  \item{object}{A Seurat object, numeric sparse symmetric graph or upper-triangle
    list with vertex count \code{n} and row indices \code{i}.}
  \item{graph}{Graph name for a Seurat object.}
  \item{workers}{Requested upper bound on native workers.}
  \item{louvain_engine}{Simple or Seurat (including Leiden).}
  \item{memory_limit_mb}{A positive process budget in MiB or zero-argument
    function returning one. Infinity leaves the host limits in effect.}
  \item{storage}{Automatic selection or a required output layout.}
  \item{tile_mb}{Optional limit on retained column charges per scan, in MiB.}
  \item{history}{Optional data frame for the same input, engine settings,
    range, output and machine. Supply \code{workers}, \code{storage} (memory or disk),
    \code{elapsed} (positive seconds), and \code{extra_mb} (positive observed
    peak above starting process RSS). Optional \code{n}, \code{edges} and
    \code{engine} and \code{r_max} columns are matched. The caller selects comparable data.}
  \item{r_max}{Effective upper resolution to plan, as a number or exact string.}
}
\description{
Estimates graph, per-worker and output storage before a scan. A column of
n integer labels needs 4n bytes before metadata. Distinct output counts
depend on the graph and path. The planning scenarios use five columns per
vertex for full-range Simple and eight for Seurat, with additional copy allowances.
For positive finite Simple windows the forecast is capped at five times the
sum of the rounded-up square root of the vertex count and the rounded-up
product of the upper resolution and mean degree. The exact optimizer uses
the original bounds. The estimate can be low or high. Zero width needs at
most one partition. The runtime still enforces separate retained-column
and process guards and automatic mode can fall back to disk.
The cap on community count does not bound the number of partitions.
}
\details{
The planner reserves 20 percent of headroom and checks the R vector heap
separately. It selects the fastest eligible historical median using the largest
observed memory increment for each setting. Otherwise it favours in-memory
output at the available worker count, followed by disk-backed tiles.
Workers, tile sizes and the process guard are reconsidered between disk
windows. A fixed checkpoint tile may need a larger limit to resume.
Estimates are not hardware-enforced caps. Bursts, other processes, page cache,
metadata, unusually wide weights and full-table reads can exhaust resources.
A missing OS limit is ignored. If no usable limit is visible the fallback is
1024 MiB of additional planning space. A failed preflight stops before search.
}
\value{
A list with vertex and edge counts, \code{storage}, \code{workers},
\code{selection}, \code{headroom_mb}, \code{estimated_peak_mb} for the
requested in-memory scenario, \code{budget_mb} for retained columns,
\code{ceiling_mb} for the RSS guard and a \code{detected} resource snapshot.
}
\examples{
MMLMemoryPlan(list(n = 4L, i = c(1L, 2L, 3L)), workers = 1L)$storage
}
\seealso{\code{\link{EnumerateLouvain}}, \code{\link{MMLReadPartitions}}}
