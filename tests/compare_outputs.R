####### Compare regenerated results with the versions committed before the run
# Usage: Rscript tests/compare_outputs.R <strict|report> <baseline dir> <report file> <files...>
# Each file is compared with the file of the same path under <baseline dir>.
# CSV files: compared on the columns of the regenerated file. A committed column with the same name
#   apart from case and '.' versus '_' counts as the same column (older versions wrote
#   CI.overlap, the current version ci_overlap). Every regenerated row must match a committed
#   row (numbers to 10 significant digits). Older versions wrote incomplete rows: committed rows
#   without an estimate (treff is NA) are left out, and are counted; in the other committed rows,
#   an NA (often conf_treff) matches any value. Committed rows that were not regenerated are
#   counted, but are not an error.
# Other files: compared byte for byte.
# In strict mode the script exits with an error if a file does not match. In both modes, it
# exits with an error if a file was not produced.

args=commandArgs(trailingOnly=TRUE)
mode=args[1]; base.dir=args[2]; report.file=args[3]; files=args[-(1:3)]
stopifnot(mode %in% c("strict","report"))

read_csv_plain=function(path){
  d=read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
  d[,!(names(d) %in% c("","X")),drop=FALSE] #row names written by older versions
}
norm_name=function(x)gsub(".","_",tolower(x),fixed=TRUE)
prep=function(d){
  num=vapply(d,is.numeric,TRUE)
  d[num]=lapply(d[num],function(x)signif(x,10))
  as.matrix(as.data.frame(lapply(d,as.character),check.names=FALSE))
}
#for each regenerated row, whether a committed row equals it wherever the committed row is not NA;
#and the number of committed rows that were matched by no regenerated row
match_rows=function(new,old){
  new=prep(new); old=prep(old)
  used=rep(FALSE,nrow(old))
  found=vapply(seq_len(nrow(new)),function(i){
    same=(old==rep(new[i,],each=nrow(old)))
    hit=rowSums(same|is.na(old),na.rm=TRUE)==ncol(old)
    used[hit]<<-TRUE
    any(hit)},TRUE)
  list(found=found,unused=sum(!used))
}

lines=c(paste0("| File | Result |"),"|---|---|")
ok.all=TRUE; produced.all=TRUE
for(f in files){
  base=file.path(base.dir,f)
  if(!file.exists(f)){res="**not produced**"; ok=FALSE; produced.all=FALSE
  }else if(!file.exists(base)){res="new file, nothing to compare with"; ok=TRUE
  }else if(grepl("\\.csv$",f)){
    new=read_csv_plain(f); old=read_csv_plain(base)
    #committed column for each regenerated column: same name, else same normalized name
    match=vapply(names(new),function(n){
      if(n %in% names(old)) return(n)
      m=names(old)[norm_name(names(old))==norm_name(n)]
      if(length(m)==1) m else NA_character_},"")
    if(anyNA(match)){
      res=paste0("**columns not in the committed file**: ",paste(names(new)[is.na(match)],collapse=", "))
      ok=FALSE
    }else{
      dropped=names(old)[!(names(old) %in% match)]
      old=setNames(old[,match,drop=FALSE],names(new))
      incomplete=if("treff" %in% names(old)) is.na(old$treff) else rep(FALSE,nrow(old))
      m=match_rows(new,old[!incomplete,,drop=FALSE])
      missing=sum(!m$found)
      ok=(missing==0)
      res=paste0(sum(m$found)," of ",nrow(new)," regenerated rows match committed rows",
                 if(missing>0) paste0(" (**",missing," do not match**)") else "",
                 "; ",m$unused," complete committed rows were not regenerated",
                 if(any(incomplete)) paste0("; ",sum(incomplete)," committed rows without treff left out") else "",
                 if(length(dropped)) paste0("; committed columns no longer written: ",paste(dropped,collapse=", ")) else "")
    }
  }else{
    ok=identical(unname(tools::md5sum(f)),unname(tools::md5sum(base)))
    res=if(ok) "identical" else "**differs**"
  }
  ok.all=ok.all && ok
  lines=c(lines,paste0("| `",f,"` | ",res," |"))
}
header=paste0("Comparison with the committed results (",
              if(mode=="strict") "a mismatch is an error" else "reported only",
              "): ",if(ok.all) "all match." else "**differences found**.")
writeLines(c(header,"",lines),report.file)
cat(header,"\n",paste(lines,collapse="\n"),"\n")
if(!produced.all || (mode=="strict" && !ok.all)) quit(status=1)
