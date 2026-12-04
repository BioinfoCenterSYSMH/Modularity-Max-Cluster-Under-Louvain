# Research interface for integer-encoded graph inputs used by MML.
MMLContinuousResearch <- function(input,lower="0",upper="Inf",include_upper=upper!="Inf",control=list()) {
 .Call("mml_continuous_scan",input,as.character(lower),as.character(upper),as.logical(include_upper),control,PACKAGE="MML")
}
