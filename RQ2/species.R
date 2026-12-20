# Optional lookup of public UniProt accessions only.
ids <- read.csv("results/RQ2/pe_diagnostics.csv")$id
a <- do.call(rbind,lapply(c(83333,9606),function(tax){
url <- paste0("https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession,organism_id,organism_name&query=%28organism_id%3A",tax,"%29%20AND%20%28reviewed%3Atrue%29")
f <- file.path(Sys.getenv("RQ_RAW",tempdir()),paste0(tax,".tsv"))
if(!file.exists(f)) download.file(url,f,mode="wb",quiet=TRUE)
d <- read.delim(f)
d[d[,1]%in%ids,]
}))
print(dim(a))
print(table(a[,2]))
print(setdiff(ids,a[,1]))
names(a) <- c("id","tax","organism")
stopifnot(!anyDuplicated(a$id),setequal(ids,a$id))
write.csv(a,"results/RQ2/species.csv",row.names=FALSE)
