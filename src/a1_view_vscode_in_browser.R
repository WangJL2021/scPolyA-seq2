# aim: view fig in chrome of drawings in vscode

library(httpgd)
start_hgd <- function(port=-1) {
  # check dev list: unigd, not httpgd
  dev_list <- dev.list()
  if (!is.null(dev_list) && any(grepl("unigd", names(dev_list)))) {
    message("httpgd device already ready, NO need to restart.")
  } else {
    # restart a device
    if(port!=-1){ hgd(port = port); }
    else { hgd(); }
  }
  w=hgd_details()
  msg=sprintf("Go ports panel, click View in editor, and paste this url:\nOr paste to chrome\n\thttp://%s:%s/live?token=%s\nstatus: %s\n",
    w$host, w$port, w$token, w$status)
  cat(msg)
}

# then run this fun before the first plot of each R session:
# start_hgd(38888) # you can specify a port
start_hgd()
# open browser
# plot
plot(1:10)
