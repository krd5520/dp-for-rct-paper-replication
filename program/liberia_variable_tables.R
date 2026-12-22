# LaTeX tables describing the BJS variables. Run after liberia_subset_process_data.R.
basepath = rprojroot::find_rstudio_root_file()
source(paste0(basepath,"/program/functions/liberia_variable_functions.R"))
variable_label_tables(basepath=basepath)
