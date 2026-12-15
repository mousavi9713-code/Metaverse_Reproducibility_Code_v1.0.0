# Run from repository root with Rscript docs/check_environment.R
expected=read.csv("docs/R_dependencies.csv",colClasses="character")
installed=installed.packages()
actual=installed[match(expected$Package,rownames(installed)),"Version"]
bad=is.na(actual)|actual!=expected$Version
print(R.version.string)
print(data.frame(expected,actual=unname(actual))[bad,,drop=FALSE])
stopifnot(as.character(getRversion())=="4.5.0",!any(bad))
print(sessionInfo())
