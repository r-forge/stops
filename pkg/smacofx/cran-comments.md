## Test environments
* local Linux Mint 22.3 install, R 4.6.2
* win-builder (devel, release, oldrel)

## R CMD check results (via devtools::check())
There were no ERRORs or WARNINGs or NOTEs. 

## Win-builder results
## r-release, r-devel and r-oldrel
There were no ERRORs or WARNINGs.

There was 1 NOTE.

* checking CRAN incoming feasibility ... [49s] NOTE
Maintainer: 'Thomas Rusch <thomas.rusch@wu.ac.at>'

Found the following (possibly) invalid DOIs:
  DOI: 10.18637/jss.v117.i07
    From: DESCRIPTION
          inst/CITATION
    Status: 404
    Message: Not Found

The DOI in the CITATION is for a new JSS publication that will be registered after publication on CRAN.

## Downstream dependencies
I have also run R CMD check on downstream dependencies of smacofx. All packages passed.

