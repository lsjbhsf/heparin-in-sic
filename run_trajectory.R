release = "2.2.0"
reference_versions = c(R = "4.4.1", lcmm = "2.2.1")
args = commandArgs(trailingOnly=TRUE)
if (length(args) != 3) stop("Arguments: input_directory model_directory output_directory")
root = dirname(normalizePath(sub("--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
inputs = normalizePath(args[1])
dir.create(args[2], recursive=TRUE, showWarnings=FALSE)
dir.create(args[3], recursive=TRUE, showWarnings=FALSE)
models = normalizePath(args[2])
out = normalizePath(args[3])
aligned = file.path(out, "aligned")
labels = file.path(out, "labels")
py = Sys.getenv("SIC_PYTHON", "python")
run = function(cmd, params) {
  status = system2(cmd, shQuote(params))
  if (status != 0) stop("An analysis step failed.")
}
rs = file.path(R.home("bin"),"Rscript")
run(py, c(file.path(root,"additional","align.py"),inputs,inputs,aligned))
for (k in c("mimic","eicu")) {
  prior = file.path(models,paste0(k,"_SIC_model_k",2:4,"_3dots96h_all.rds"))
  refit = file.path(models,paste0(k,"_96"),paste0("refit_k",2:4,".rds"))
  if (!all(file.exists(prior) | file.exists(refit))) {
    run(rs,c(file.path(root,"trajectory","trajectory_lcmm.R"),k,"96",inputs,models))
  }
  for (g in 2:4) {
    run(rs,c(file.path(root,"trajectory","update_models.R"),k,as.character(g),models,aligned,labels))
  }
}
run(py,c(file.path(root,"additional","window.py"),labels,aligned,out))
capture.output(sessionInfo(),file=file.path(out,"session.txt"))
