args       <- commandArgs(trailingOnly = TRUE)
inDir      <- args[1]
basename   <- args[2]
writeLoc   <- args[3]

require(glmmTMB)
require(R.matlab)

# Get session information
info <- sessionInfo()

# Get X
data_X <- readMat(file.path(inDir, paste0(basename, "_file_X.mat")))
data_y <- readMat(file.path(inDir, paste0(basename, "_file_ymat.mat")))

# Make a table out of it
data <- as.data.frame(data_X$X)
colnames(data) <- unlist(data_X$colnames)

# Assign y
data$y <- data_y$ymat

# Assign timepoint
data$timepoint <- unlist(data_X$eid)

# Assign IID
data$IID <- unlist(data_X$iid)

# Assign FID
data$FID <- unlist(data_X$fid)

# Create timepoint as factor variable
data$timepoint <- as.factor(data$timepoint)

# Create control structure
ctrl <- glmmTMBControl(optCtrl=list(iter.max=5000, eval.max=5000))

# Fit model
elapsed <- system.time(
  mdl <- glmmTMB(y ~ 1 + Basis_1 + Basis_2 + Basis_3 + Basis_4 + Basis_5 + 
                   Other_1 + Other_2 + Other_3 + Other_4 + Other_5 + Other_6 +
                   Other_7 + Other_8 + Other_9 + us(timepoint + 0|FID) + us(timepoint + 0|IID), 
                   data, REML=F, dispformula =~0, control = ctrl))

# Get table of coefficients
ff  <- coef(summary(mdl))
tbl <- as.data.frame(ff[["cond"]])
saveName <- file.path(writeLoc, paste0("glmmTMB_coefficients-", basename, ".csv"))
write.csv(tbl, file = saveName, row.names = F)

# Get table of random effects
vv <- VarCorr(mdl)
toPaste <- vv$cond$FID[,]
saveName <- file.path(writeLoc, paste0("glmmTMB_varCovar-FID-", basename, ".csv"))
write.csv(toPaste, file = saveName, row.names = F)

toPaste <- vv$cond$IID[,]
saveName <- file.path(writeLoc, paste0("glmmTMB_varCovar-IID-", basename, ".csv"))
write.csv(toPaste, file = saveName, row.names = F)

# Attempt to extract warning, if any
if(exists("last.warning", envir = baseenv()))
{
    toPaste  <- names(last.warning)
    saveName <- file.path(writeLoc, paste0("glmmTMB_varCovar-warning-", basename, ".txt"))
    fileConn <- file(saveName)
    writeLines(toPaste, fileConn)
    close(fileConn)
}

# Save
saveName <- file.path(writeLoc, paste0("glmmTMB_model-", basename, ".Rds"))
save(mdl, elapsed, tbl, vv, info, file = saveName)