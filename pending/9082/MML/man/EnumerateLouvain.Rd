\name{EnumerateLouvain}
\alias{EnumerateLouvain}
\title{Enumerate Louvain or Leiden resolution paths on a Seurat SNN graph}
\usage{
EnumerateLouvain(object, graph = NULL, k = NULL,
                 weights = c("auto", "jaccard", "stored"),
                 split_points = "auto", r_max = Inf, workers = NULL,
                 max_clusters = 101, louvain_engine = c("simple", "seurat"),
                 simple.control = list(), seurat.control = list(),
                 checkpoint_dir = NULL, checkpoint_parts = 64L,
                 memory_limit_mb = Inf, storage = c("auto", "memory", "disk"),
                 output_dir = NULL, tile_mb = Inf, history = NULL)
}
\arguments{
  \item{object}{A Seurat object containing an undirected, nonnegative graph.}
  \item{memory_limit_mb}{Total process planning limit in MiB, including current
    RSS. A zero-argument function can supply a fresh limit between tiles.
    System, job and R heap constraints are also checked. See \code{\link{MMLMemoryPlan}}.}
  \item{storage}{Automatic selection, a data frame in memory, or disk-backed
    membership. Automatic mode can retry on disk if the guard trips.
    Read selected columns with \code{\link{MMLReadPartitions}}.}
  \item{output_dir}{Parent directory for a new disk run. The default session
    temporary directory expires when R exits. Keep the binary files and index together.}
  \item{tile_mb}{Optional additional per-window allowance in MiB for retained
    membership columns across all workers. Free windows can be subdivided.
    Checkpoint windows are fixed to preserve their identities.}
  \item{history}{Optional data frame of comparable completed runs. See
    \code{\link{MMLMemoryPlan}}. For checkpoints it selects a worker ceiling only.}
  \item{graph}{A graph name. Defaults to the default assay's \code{_snn}
    graph, then to the unique graph with a name ending in \code{snn}.}
  \item{k}{Positive integer. In default auto mode, omit it for automatic
    selection or supply it to use the fixed table at \code{min(k, 65536)}.
    In explicit Jaccard mode, supply the construction
    neighbour count for strict decoding, including when working with a
    subset of a larger graph. Omit \code{k} for stored weights.}
  \item{weights}{The default \code{"auto"} constructs a sparse graph with
    bounded Jaccard fractions and uses it for enumeration. Explicit
    \code{"jaccard"} requires a compatible encoding of the source weights.
    Explicit \code{"stored"} uses the exact binary rationals represented
    by the source doubles.}
  \item{split_points}{With the default \code{"auto"}, Simple chooses initial
    cuts using the graph and the worker count. It estimates quantiles of
    singleton edge thresholds in the active search range. The threshold
    for edge \eqn{ij} is \eqn{B w_{ij}/(d_i d_j)}, where \eqn{d_i} is
    weighted degree and \eqn{B} is the sum of weighted degrees. The planner
    uses up to 4096 positive undirected edges from components requiring
    search. It chooses up to 16 initial intervals, bounded by the worker
    count. The edge sample determines starting cuts only. All resulting
    resolution intervals and exact endpoints are enumerated. The selected
    strategy, cuts and event counts are in
    \code{settings$search_plan$initial_plan}. Seurat
    retains the automatic cuts 0.5, 1 and 2 inside the requested range.
    Accelerated Seurat Louvain with multiple workers adds quadratically
    spaced cuts, and powers of two in an unbounded search. Workers claim
    unprocessed intervals from a shared queue. The exact cuts are in
    \code{settings$search_plan$scan_split_points}.
    You may also supply a vector of finite, nonnegative resolution values. Distinct
    points strictly inside the search range split it into intervals. Use
    \code{numeric(0)} or \code{NULL} for a single initial interval. Numeric values are interpreted
    using their shortest round-trip decimal representation. Character values
    can specify an exact decimal or fraction, for example \code{"108/95"}.
    For decimals supplied as strings in scientific notation, the absolute
    value of the exponent must be at most 10000.}
  \item{r_max}{Inclusive maximum resolution. The default \code{Inf} covers
    all nonnegative resolutions. A finite upper limit can be a numeric value
    or an exact character value with the same exponent limit as
    \code{split_points}. \code{r_max = 0} evaluates only zero. After a
    successful call with a finite \code{r_max}, the function reports the
    requested finite resolution range.}
  \item{workers}{Maximum number of concurrent native enumeration threads, as
    a positive integer. The default \code{NULL} uses up to four threads,
    subject to \code{parallelly::availableCores()}. Simple caps its pool at
    the hardware thread count and can also continue branches created inside
    an initial interval. Seurat workers
    each process one initial interval at a time. Use \code{workers = 1L}
    for serial execution.}
  \item{max_clusters}{Maximum number of clusters in a returned partition,
    inclusive. Supply a positive whole number or \code{Inf}. The default
    \code{101} targets analyses of up to 101 subclusters. Use \code{Inf}
    for the full path over the requested resolution range.}
  \item{louvain_engine}{Select the original deterministic MML Louvain engine
    (\code{"simple"}, the default), or the exact arithmetic version of Seurat
    5.5's seeded Louvain or Leiden workflows (\code{"seurat"}).}
  \item{checkpoint_dir}{Optional directory for durable Simple-engine intervals. See \code{\link{MMLResume}}. After a cooperative pause, the return value is a checkpoint status.}
  \item{checkpoint_parts}{Target number of durable intervals with automatic planning.}
  \item{simple.control}{Named list of overrides for \code{graph}, \code{k},
    \code{weights}, \code{split_points}, \code{r_max}, \code{workers}
    and \code{max_clusters}. Branch continuation, move reuse and contraction
    inheritance are built into Simple. Omit \code{branch_continuation}, \code{reuse_moves} and
    \code{contraction_inheritance} from this list. Only the selected
    engine's list is evaluated.}
  \item{seurat.control}{Named list accepting the same overrides and the
    Seurat-specific arguments below. Its entries take precedence over the
    corresponding top-level search settings.}
}
\description{
Returns every distinct final partition with at most \code{max_clusters}
clusters produced as the generalized modularity resolution varies across the
requested range on a fixed graph. The package evaluates classical
Newman--Girvan modularity at scoring resolution one on the retained partitions.
Other evaluation criteria can be applied to their cell memberships.
}
\details{
The Louvain engines and classical modularity scores ignore diagonal entries.
They use each off-diagonal undirected edge once. Auto mode divides every
positive off-diagonal edge weight by \code{scale}, the larger of one and the
largest off-diagonal weight (one for an edgeless graph). For each candidate
\eqn{k}, it replaces each scaled weight with the nearest fraction
\eqn{t/(2k-t)} for positive integers \eqn{t} from 1 through \eqn{k}.
The nearest fraction is determined from the exact ratio of the original
stored weight to the scale. If rounding leaves its position relative to a
midpoint ambiguous, an exact comparison resolves it. A midpoint tie
selects the smaller \eqn{t}. With no supplied \code{k}, auto first seeks
the smallest compatible \code{k} from 1 through 65536. At scale one it
recognizes canonical binary64 Jaccard weights; at larger scales it tests
the exact ratios for membership in the dictionary. When approximation
is needed, auto selects the \code{k} from 1 through 128 that attains
the smallest maximum absolute error across scaled weights using exact comparisons. Equal errors
favour the smaller \code{k}. The \code{k=128} table alone has a worst-case
absolute error of at most about \eqn{1/129} (0.00775).

An explicit \code{k} selects the fixed table at \code{min(k, 65536)}.
For example, with \code{k=2} and \code{scale=1}, an edge of weight 0.36
becomes 1/3, a difference of about 0.0267. The function records the
actual maximum error and enumerates the transformed graph for any error magnitude.
Positive diagonals become one and zeros stay zero, preserving all edge
positions. The returned sparse graph records the numeric representation
of the selected fractions. The C++ engine uses the integer overlaps and
\code{k} to compute with the exact fractions.

Explicit \code{weights="jaccard"} preserves the strict decoder. Each
off-diagonal weight must equal the rounded double for an overlap fraction
at the selected \code{k}. With omitted \code{k}, the decoder tries positive
integers through the graph vertex count and takes the first exact match.

The hard auto limit of 65536 is independent of cell count. One constant
common denominator converts all possible positive weights to bounded
integers. With at most \eqn{n(n-1)/2} undirected off-diagonal edges, this
bounds the integer total weighted degree by a constant times \eqn{n^2}.
The bundled \file{AutoProjection.lean} applies to every symmetric
graph encoded by integer overlaps for a common \eqn{1\leq k\leq K},
with diagonal entries omitted. The integer codes are sufficient input.
They may come from neighbour lists or directly from projection.
For fixed \eqn{K} and positive \eqn{n}, \code{arithmetic_n14} proves a
uniform upper bound of \eqn{C(K)n^{14}} arithmetic operations for the
deterministic Simple reference algorithm on the encoded graph, even when
the selected \eqn{k} varies by input. Each exact scalar operation counts
as one step. The \code{scores_exact} theorem characterizes the scored rows
as precisely the partitions reachable at some nonnegative resolution paired
with their classical modularity. A separate theorem for the
Leiden model bounds candidate score entries by \eqn{O(n^{21})} for a fixed
outer iteration count. Seurat Louvain has separate start and iteration
settings. The production R/C++ implementation is checked by regression tests.

The Simple engine starts each level with singleton units, visits them
in order of their smallest original cell index (object column order), and
chooses the highest strictly positive gain among neighbouring communities.
Equal positive gains favour the smaller current community slot. A tie with
staying leaves the unit in place. Empty slots are not move targets.
After a sweep with no moves, communities are contracted, preserving their
weighted volumes. No singleton reassignment or random restarts are applied.

The branch scanner splits the current range where the winning move changes.
When the endpoint winners differ, the scanner tests their intersection.
If they meet inside the interval and no candidate scores higher there,
linearity certifies the winner on each side. The exact tie rule determines
the owner of the intersection, including a third group winning just that
point. Otherwise the scanner constructs the general upper envelope.
It applies the Simple tie rules at exact endpoints and continues each branch
from the shared state. At contraction, the new adjacency rows reuse or sum
existing weights. On the first sweep of a new level, a unit that stood
alone at convergence in the previous level can reuse its stay decision if
its current group has zero remaining volume after excluding the unit.
Each candidate is a union of previous groups with nonpositive scores.
The sum of their scores is nonpositive throughout the same branch,
including any endpoint it contains.

When a branch would exceed the scanner's snapshot budget, an exact
trajectory scan handles that subinterval. In this scan, integer arithmetic
tracks changes in affine move comparisons. At a
boundary the engine reuses an adjacent trajectory when its move choices also
win under the boundary tie rules. Otherwise it evaluates the exact point.
Successive trajectories may reuse a prefix of certified moves.
For each newly evaluated move, compare the chosen target with every eligible challenger.
The earliest possible overtake anywhere on the latter run certifies
the open interval before that root. Each interval starts from the same
working graph with the same vertex order. Under automatic scheduling the
Simple engine reports its chosen cuts in \code{settings$split_points}.
To request the original four ranges, set \code{split_points=c(0.5, 1, 2)}.
The interval starting at a split point evaluates that point exactly. The
membership at a finite \code{r_max} is included if it meets the cap. Threads share
the read-only graph and maintain independent Louvain states.
For Simple, \code{settings$search_plan$scheduler} records elapsed seconds
for the worker pool, time spent outside its idle wait for each worker,
and per-worker counts of initial intervals and accepted branch jobs.
The pool timer covers the parallel search phase of the public call.
Outputs are merged in resolution order. Identical partitions receive one
ID, adjacent pieces with the same output are coalesced, and exact scores
determine all tied maximizers among the retained partitions.
On large graphs, time and output size can be substantial.

For Simple, connected components retain the original relative vertex order and share the
full graph's weight scale. Isolated vertices and disjoint cell pairs have
closed-form paths. The exact start of the all-singleton tail is computed
from the working graph, independently of the requested range.

For a finite cluster cap, Simple can certify a resolution above which every
partition returned by this Louvain algorithm exceeds the cap. The certificate
uses the graph's edge weights and weighted degrees and the strict gain required
for a move from the initial partition. The scan may stop at that boundary.
Cluster counts can decrease as resolution increases. The scan includes
eligible partitions that reappear after an ineligible partition.

Seurat Louvain uses graph column order and Seurat 5.5's Java random
generator, permutations, tie handling and multiple starts. It traces the
affine comparisons on each executed path and selects the best start at
each resolution. The earliest start wins an exact tie. Crossings between
start scores can change the winner inside an interval where every start's
partition is constant. The scan evaluates exact points and right limits.
The cap counts groups after singleton processing. MML can predict this
count before assigning singleton recipients. With \code{seurat.control}
entry \code{accelerate = TRUE} (default), Louvain algorithms 1 and 2
reuse certified prefixes, stay decisions and reduced graphs. With automatic
splitting, multiple workers draw smaller interval jobs from a shared queue.
Set \code{accelerate = FALSE} to disable prefix reuse and use the baseline search schedule.
Leiden follows its own path. The \code{settings$search_plan$reuse} list records
visits skipped by prefix reuse and stay decisions, including exact endpoint reuse.
With \code{seurat.control} entry \code{keep.raw = TRUE} (default), MML retains all optimizer labels,
including those filtered from the final table. With \code{keep.raw = FALSE}
for algorithms 1 or 2, MML omits the raw tables and reports missing raw IDs
in queries. It can then skip intervals certified by the number of connected
components containing strictly positive excess edges. Each such component
must contribute at least one nonsingleton group. When all starts fail the
cap, crossings of their quality scores have no effect on the final output.
The \code{certified_exclusions} table in \code{settings$search_plan} gives
left-closed, right-open ranges, intersected at execution with the requested domain.
Native Seurat uses
double precision, so its result can differ at rounding-sensitive decisions.

The following entries of \code{seurat.control} map to \code{FindClusters}:
\describe{
  \item{\code{algorithm}}{1 (default) or \code{"louvain"} for Louvain;
    2 for Louvain with multilevel refinement; 4 or \code{"leiden"} for
    the exact arithmetic version of the Seurat 5.5 / leidenbase 0.1.36
    RBConfiguration workflow. Algorithm 3 (SLM) raises an error.}
  \item{\code{modularity.fxn}}{1 (default) uses weighted degrees and
    the requested domain. Objective 2 uses unit node weights and caps
    the continuous domain at \code{min(r_max, 1)}, inclusive. These
    objective choices apply to algorithms 1 and 2.}
  \item{\code{n.start}, \code{n.iter}, \code{random.seed}}{Number of
    starts (default 10), maximum outer iterations per start (10), and
    seed for the Java random generator shared across Louvain starts (0).
    Leiden runs one seeded trajectory for exactly \code{n.iter} iterations.
    Values of \code{random.seed} less than one map to one in Leiden.}
  \item{\code{group.singletons}}{With \code{TRUE} (default), each singleton
    joins the group to which it has the highest mean edge weight among groups
    initially containing at least two cells. Earlier assignments update the
    group means. Ties use R's default sampling algorithm with seed 1 and
    MML restores the caller's RNG state. If all cells are singletons,
    MML retains their separate labels, where native Seurat can fail.
    With \code{FALSE}, singletons share the label \code{"singleton"} as
    in serial Seurat 5.5. MML honors this argument at every worker count.}
  \item{\code{resolution}}{One or more fixed resolutions to query in
    input order. Defaults to 0.8; supply exact decimal or fraction strings
    for precise boundary queries, or \code{NULL} to skip queries. The
    continuous scan is determined by the effective domain at every setting.}
  \item{\code{graph.name}, \code{cluster.name}, \code{verbose}}{Graph alias
    agreeing with \code{graph} when both are supplied; an optional name
    per queried resolution; and a logical switch for progress feedback
    (default \code{TRUE}). Active Seurat identities are preserved.}
  \item{\code{initial.membership}, \code{node.sizes}}{For Leiden, supply one
    positive integer per vertex in graph column order. Initial group labels lie
    between 1 and the number of vertices, inclusive. Defaults are separate
    cells with node size one.}
  \item{\code{leiden_method}, \code{leiden_objective_function}}{Algorithm 4
    implements \code{"leidenbase"} with \code{"modularity"} (RBConfiguration).
    A request for the alternative igraph backend or CPM raises an error.}
  \item{Other arguments}{Explicit Leiden controls require algorithm 4.
    Deprecated \code{method} raises an error. \code{temp.file.location}
    accepts a path for interface compatibility. The in-memory graph input
    requires \code{edge.file.name} to be NULL or an empty string.}
}
In the default Seurat 5.5 call to leidenbase 0.1.36, each positive SNN matrix
entry produces a directed unit arc, including diagonal self-loops. The
Leiden optimizer uses this support graph. Classical modularity scoring and
singleton reassignment use the selected off-diagonal weights, including
the transformed weights in auto mode. The finite
cluster cap applies to final memberships. The Leiden trace evaluates rational
endpoints exactly; its domain includes zero as an extension of the native
positive-resolution interface. Exact arithmetic can change a decision near
a native floating-point tie. For algorithm 4 the effective seed and the
optimizer and scoring graph conventions are stored in \code{settings}.
}
\section{Simple engine snapshot memory}{
Set \env{MML_OPTIONAL_MEMORY_MIB} before a call to choose the optional snapshot allowance
in whole MiB. The default is 512. Zero disables this pool. The workers and connected
components of a search plan share this allowance. It covers optional retained search
states and their explicitly reserved data. Graph, working and output allocations
contribute separately to process memory. See \code{settings$search_plan$optional_memory}
for the configured allowance, highest reservation and counts of requests and denials.
}
\value{
Use \code{\link{MMLResults}(object)} to read the result from the returned
Seurat object or a previously saved object. Its tables are:
\itemize{
  \item \code{partitions}: a cell column and one integer membership column for
    each distinct partition. Cells outside a selected subgraph receive \code{NA}.
  \item \code{intervals}: partition ID, exact rational endpoints lower/upper,
    endpoint inclusion flags and number of clusters. \code{"Inf"} marks the
    unbounded tail. A singleton point has equal closed endpoints. With a
    finite cluster cap, excluded resolutions can leave gaps between intervals.
  \item \code{scores}: partition ID, number of clusters, classical modularity
    as a double and an exact fraction, and an exact maximum flag \code{is_max}.
  \item \code{recommendation}: the earliest attained resolution among all
    maximum-score partitions, reported as an exact string and a numeric
    approximation. A status of \code{"open_infimum"} indicates that the
    minimum does not exist: the recommended minimum is \code{NA}, and the
    infimum and a concrete interior representative with its partition ID
    are supplied. Use the exact strings to reason about boundary ties.
    With zero total off-diagonal weight, classical modularity and the
    recommendation are undefined. If no partition meets the cap, the
    status is \code{"no_eligible_partition"}, the partitions table contains
    only its cell column, and the interval and score tables have zero rows.
}
With \code{weights="auto"}, \code{auto_graph} contains the transformed
sparse graph. The source graph is available at \code{object[[graph]]}.
The \code{settings$auto_weights} list records \code{selection},
\code{initial_k_limit}, \code{k_limit}, the selected \code{k_used},
the scaling factor \code{scale}, and four off-diagonal diagnostics.
\code{edge_count} and \code{changed_edges} count all and changed undirected
edges, respectively. \code{max_abs_change} compares source and transformed
weights. \code{max_scaled_error} is the achieved maximum absolute difference
between the scaled source weights and the transformed weights. Both
diagnostics compare stored standard double values.
The partitions, resolution intervals and scores refer to the
selected weight model.

The \code{settings} list stores the selected graph, vertex order, weight
interpretation, \code{max_clusters}, requested resolution limit
\code{r_max}, split points and worker information. Resolution boundaries
are returned as exact strings. Within Simple's \code{settings}, \code{search_plan}
reports the mode (\code{edgeless}, \code{matching}, \code{components}, or
\code{connected}), \code{n_components}, \code{component_sizes} in order of
the earliest cell, the off-diagonal edge count \code{n_edges}, and the exact
inclusive \code{singleton_tail_start}. It also records the scan limit
\code{scan_r_max} and its inclusion flag \code{scan_upper_closed}.
The Simple output field \code{settings$simple.control} records the three
built-in features for compatibility with readers of earlier results.
In the search plan, \code{contraction_inheritance} records support for inheritance,
\code{inheritance_candidates} counts visits checked for a reusable stay,
and \code{inherited_stays} counts visits that reused the stay decision.
A unit can contribute visits on multiple resolution branches.
At the original level, \code{root_threshold_stays} counts visits decided by
the singleton threshold. \code{root_multicell_stays} counts visits at which
twice the lower bound on the current group's score exceeds or equals the
upper bound on all positive contributions. Each visit counts once for the
first applicable decision shortcut, before output is filtered by cluster count.
For Seurat, \code{settings$effective_r_max} records the domain endpoint
and \code{settings$search_plan} reports the trace run counts.
The \code{raw} tables retain size-ordered optimizer labels plus one and
their complete resolution intervals. The final \code{partitions} table
uses canonical labels after singleton handling. \code{queries} records
each query's exact resolution, raw and final IDs, and status
(\code{ok}, \code{filtered_max_clusters}, \code{outside_r_max},
or \code{outside_modularity_domain}); a filtered in-domain query retains its
raw ID. \code{query_idents} gives native-style factor labels for successful
queries and missing values for the other queries.
Repeating the call replaces this tool's result in the returned object.
}
\references{
The Seurat engine follows the \href{https://github.com/satijalab/seurat/blob/v5.5.0/src/ModularityOptimizer.cpp}{Seurat 5.5 optimizer}
and \href{https://github.com/satijalab/seurat/blob/v5.5.0/R/clustering.R}{\code{FindClusters} interface}.
Default core detection uses \href{https://parallelly.futureverse.org/reference/availableCores.html}{\code{parallelly::availableCores()}}.
The numeric thread-count argument follows the convention in
\href{https://search.r-project.org/CRAN/refmans/RcppParallel/html/setThreadOptions.html}{RcppParallel's
\code{setThreadOptions(numThreads)}}. This package uses native C++ threads.
}
\examples{
cells <- c("A", "B", "C")
counts <- Matrix::Matrix(matrix(1, 2, 3,
    dimnames = list(c("gene1", "gene2"), cells)), sparse = TRUE)
obj <- SeuratObject::CreateSeuratObject(counts)
g <- matrix(1/3, 3, 3, dimnames = list(cells, cells))
diag(g) <- 1
g[1, 2] <- g[2, 1] <- 1
obj[["RNA_snn"]] <- SeuratObject::as.Graph(Matrix::Matrix(g, sparse = TRUE))
obj <- EnumerateLouvain(obj, "RNA_snn", k = 2, workers = 1L)
out <- MMLResults(obj)
out$settings$auto_weights
out$auto_graph
out$scores
out$recommendation

limited <- EnumerateLouvain(obj, "RNA_snn", k = 2,
                            split_points = c("1/4", "1/2"),
                            r_max = "3/4", workers = 2L, max_clusters = 2)
MMLResults(limited)$settings$r_max
full <- EnumerateLouvain(obj, "RNA_snn", k = 2, max_clusters = Inf)
MMLResults(full)$scores
seeded <- EnumerateLouvain(obj, "RNA_snn", k = 2, louvain_engine = "seurat",
                          r_max = 1, workers = 1L,
                          seurat.control = list(algorithm = 2L, n.start = 2L,
                                                resolution = c("1/2", "4/5")))
MMLResults(seeded)$queries
}
