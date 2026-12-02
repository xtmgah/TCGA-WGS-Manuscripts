#!/usr/bin/env Rscript
scripts <- c('survival','nnet','knitr','rmarkdown','jsonlite')
missing <- scripts[!vapply(scripts,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install these R packages: ',paste(missing,collapse=', '))
if(!rmarkdown::pandoc_available()) stop('Install Pandoc to render the HTML reports.')
cat(R.version.string,'\n')
for(pkg in scripts) cat(pkg,as.character(packageVersion(pkg)),'\n')
cat('Pandoc',as.character(rmarkdown::pandoc_version()),'\n')
