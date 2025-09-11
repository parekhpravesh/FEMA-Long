require(glmmTMB)
require(R.matlab)

# List of experiments to work with
workDir <- "/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp005_randCov_same_FSE/glmmTMB"
listFiles <- list.files(path = workDir, pattern = glob2rx("*nyVars-00001*"))

# Initialize a results object
allTiming   <- data.frame(matrix(data = NA, nrow = length(listFiles)*5, ncol = 6))

# Rename columns
colnames(allTiming) <- c("Model", "T1", "T2", "T3", "T4", "T5")

# Get session information
info <- sessionInfo()

count <- 1

# Create control structure
# ctrl <- glmmTMBControl(optCtrl=list(iter.max=5000, eval.max=5000))
# , control = ctrl

# For every experiment, make a list of repeats, and do estimation
for (files in listFiles)
{
  # Make a list of repeats
  listReps <- list.files(path = file.path(workDir, files), pattern = glob2rx("rep*_file_X.mat"))
  
  iter <- 1
  # Go over every repeat
  for (repeats in listReps)
  {
    # Make basename
    basename <- sub("_file_X.mat", "", repeats)
    
    # Get X
    data_X <- readMat(file.path(workDir, files, paste0(basename, "_file_X.mat")))
    
    # Get y
    data_y <- readMat(file.path(workDir, files, paste0(basename, "_file_ymat.mat")))
    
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
    
    # Fit model
    elapsed <- system.time(
      mdl <- glmmTMB(y ~ 1 + Basis_1 + Basis_2 + Basis_3 + Basis_4 + Basis_5 +
                       Other_1  + Other_2  + Other_3  + Other_4  + Other_5  + 
                       Other_6  + Other_7  + Other_8  + Other_9  + Other_10 + 
                       Other_11 + Other_12 + Other_13 + Other_14 + Other_15 + 
                       Other_16 + Other_17 + Other_18 + Other_19 + Other_20 + 
                       Other_21 + Other_22 + Other_23 + Other_24 + Other_25 + 
                       Other_26 + Other_27 + Other_28 + Other_29 + Other_30 + 
                       Other_31 + Other_32 + Other_33 + Other_34 + Other_35 + 
                       Other_36 + Other_37 + Other_38 + Other_39 + Other_40 + 
                       Other_41 + Other_42 + Other_43 + Other_44 +
                       us(timepoint + 0|FID) + us(timepoint + 0|IID), 
                     data, REML=F, dispformula =~0))
    
    # Update entries in the table
    allTiming$Model[count] <- files
    
    allTiming[count, iter+1] <- elapsed["elapsed"]
    iter <- iter + 1
  }
  count <- count + 1
}

# Save
saveName <- file.path(workDir, paste0("timeit_glmmTMB_default.Rds"))
save(allTiming, file = saveName)
write.csv(allTiming,   file = gsub(".Rds", ".csv",   saveName), row.names = F)