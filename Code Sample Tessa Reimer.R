# Packages needed for this analysis---------------------------------------------
library(CORElearn)
library(nnet)
library(randomForest)

# First, need to import the data and perform data cleaning----------------------
# Import data
data <- read.csv("METABRIC_RNA_Mutation.csv", header = TRUE)

# Get the desired subset of the data (containing detailed breast cancer types 
# & mRNA levels)
breast_cancer <- data[, c(5, 32:520)]

# Check for any missing data in terms of diagnosis
table_og <- table(breast_cancer$cancer_type_detailed)
missing_data <- which(breast_cancer$cancer_type_detailed=="")

# Input error- only supposed to be 5 categories, so identify all rows with input
# errors
input_error <- which(breast_cancer$cancer_type_detailed=="Breast")

# Remove Metaplastic Breast Cancer since there is only 1 observation 
# (can't have in both test and training data)
meta <- which(breast_cancer$cancer_type_detailed=="Metaplastic Breast Cancer")

# Cleaned Data set
breast_cancer_clean <- breast_cancer[c(-input_error, -missing_data, -meta), ]

# Check that all missing data/errors have been removed from the cancer type 
# variable
table_new <- table(breast_cancer_clean$cancer_type_detailed)
breast_cancer_clean$cancer_type_detailed <- 
  as.factor(breast_cancer_clean$cancer_type_detailed)
n <- nrow(breast_cancer_clean)
n_col <- ncol(breast_cancer_clean)

# Check if there are any missing values for any mRNA levels
is_missing <- c()
for(i in 2:n_col){
  missing <- c()
  for(j in 1:n){
    missing[j] <- ifelse(breast_cancer_clean[j,i]=="", 1, 0)
  }
  is_missing[i] <- ifelse(sum(missing)==0, "None", "Missing")
}
missing_mrna <- table(is_missing)
# This dataset is now complete

# Next, we need to determine if there are any outliers in our mRNA values-------
# This will be important later in the analysis (when choosing a distance measure)
# Outliers will be defined as any values outside the lower/upper fence 
# Where the lower fence is Q1-(1.5*IQR) and the upper fence is Q3+(1.5*IQR)
outliers <- c()

for(i in 2:n_col){
  out <- boxplot.stats(breast_cancer_clean[,i])$out
  outliers[i] <- ifelse(length(out)>0, "Outliers", "No Outliers")
}

table(outliers)
# 484 of the genes have outliers, 5 have no outliers. Suggests we will need to 
# choose a robust distance measure in our analysis

# Split the data into training/test sets ---------------------------------------
# To ensure model validity and reliability, create a training set (used for
# fitting the models) and a test set (used for evaluating the models). Will use
# 70/30 split for training/test data. 

# Set seed so results are reproducible  
set.seed(7815260)

# Create a training and testing set
indices <- sample(1:n, (0.7*n))
train_cancer <- breast_cancer_clean[indices, ]
test_cancer <- breast_cancer_clean[-indices, ]

# Create separate datasets: one just containing features (covariates) and then 
# one just containing responses to use later in analysis. 
train_features<-train_cancer[, -1]
train_response<-train_cancer[, 1]
test_features<-test_cancer[, -1]
test_response<-test_cancer[, 1]

# Next, perform feature selection. ---------------------------------------------
# Currently, we have more covariates than we do data points (which can be 
# problematic), so we will use feature selection to select a subset of genes 
# that are most important and should be included in our classification model.
# Use method ReliefF, since this tells us importance of feature independent of 
# model (rather than for a specific model). This is important for us as we want 
# to fit several classification models, so features need to be important 
# overall, not just for one specific model. ReliefF is also very robust and can 
# handle noisy and highly correlated data, which is important for gene 
# expression data. Only perform feature selection on training data to prevent
# data leakage. Pick ReliefFExpRank method as it uses Manhattan distance, which 
# is more robust to outliers (compared to Euclidean distance).

# Run the ReliefF algorithm and order genes according to their importance
att <- attrEval("cancer_type_detailed", train_cancer, estimator="ReliefFexpRank")
att_ordered <- att[order(att, decreasing=TRUE)]
att_50 <- att_ordered[1:50]
cancer_subset <- names(att_50)

# Grab the columns for the 50 most important genes and create subset of only 
# these genes & cancer type to use in remainder of analysis. 
indices_genes <- match(cancer_subset, names(breast_cancer_clean))
breast_cancer_sub <- breast_cancer_clean[, c(1, indices_genes)]

# Fitting supervised learning models & performing predictions ------------------
# Now, we can use supervised learning techniques to classify individuals into 
# breast cancer types. First, implement multinomial logistic regression 
# (multiclass problem). Fairly flexible model, since it doesn't assume normality
# of covariates, and it is fairly easy to understand and interpret, which is a 
# benefit. Assumptions for logistic regression (e.g. Lack of multicollinearity, 
# lack of influential observations, etc) were checked and seem reasonable for 
# the subset data containing only 50 genes (not necessarily appropriate for 
# original dataset containing all genes). 

# Train the logistic regression model on training data 
logit_fit <- multinom(cancer_type_detailed~., data=train_sub, trace=FALSE)
# Use this trained model for predicting breast cancer type for test data
predicted_logit <- predict(logit_fit, test_feat_sub)
# Obtain a confusion matrix for model evaluation
cm_logit <- table(predicted_logit, test_resp_sub)

# Next use random forest for prediction. Can inherently handle multiclass 
# classification, and tends to perform well for a variety of classification 
# problems. Also robust to outliers, although not interpretable (not an issue 
# here as goal is accurate classification). Non-parametric so no assumptions for 
# distribution of data. Need 2 tuning parameters: number of variables considered 
# at each split in tree is sqrt(p), the industry standard, so approximately 7. 
# Number of trees built in each forest was chosen to be 1000. Fine tuning for 
# number of trees is not recommended for classification task, so it was not 
# performed, but did assess convergence of out-of-bag error rate to ensure 1000 
# was enough trees. By 1000 trees, error rate is flat so has converged. 
# Fit the random forest to training data
rf_fit <- randomForest(cancer_type_detailed~., data=train_sub, ntree=1000)
# Predict breast cancer classification for testing data
rf_predicted <- predict(rf_fit, newdata=test_sub, type="response")
# Obtain a confusion matrix for model evaluation
cm_rf <- table(rf_predicted, test_resp_sub)
# Plot errors to ensure that out-of-bag error rate has converged
plot(rf_fit, main="Random Forest for Feature Selected Data")

# Model Evaluation -------------------------------------------------------------
# In addition to confusion matrices, we will use macro average precision, macro 
# average recall, and macro average F1-score to evaluate the two models.
# Very important to use these metrics as breast cancer classes are very 
# imbalanced, so using usual precision/accuracy will not accurately capture 
# model performance (would be dominated by performance in dominant class).
# Create a function to compute the macro average precision. 
# Need to pass confusion matrix as argument.
precision_calc <- function(confusion_matrix){
  precision<-c()
  for(i in 1:4){
    precision[i] <- ifelse(sum(confusion_matrix[i,])==0,0, 
                           diag(confusion_matrix)[i]/
                             (diag(confusion_matrix)[i]+sum(confusion_matrix[i,-i])))
  }
  avg_precision <- mean(precision)
  return(avg_precision)
}

# Create a function to compute the macro average recall. 
# Need to pass confusion matrix as argument.
recall_calc <- function(confusion_matrix){
  recall<-c()
  for(i in 1:4){
    recall[i] <- diag(confusion_matrix)[i]/
      (diag(confusion_matrix)[i]+sum(confusion_matrix[-i,i]))
  }
  avg_recall <- mean(recall)
  return(avg_recall)
}

# Create a function to compute the macro F1-score. 
# Need to pass precision and recall (calculated using above functions) as arguments.
F1<-function(prec, rec){
  F1_macro <- 2*(prec*rec/((prec^-1)+(rec^-1)))
  return(F1_macro)
}

# Run these functions to get desired values for both the logistic regression and 
# random forest models

# Logistic Regression
precision_logit <- precision_calc(cm_logit)
recall_logit <- recall_calc(cm_logit)
F1_logit <- F1(precision_logit, recall_logit)

# Random Forest
precision_rf <- precision_calc(cm_rf)
recall_rf <- recall_calc(cm_rf)
F1_rf <- F1(precision_rf, recall_rf)


# These values, along with the confusion matrix, are then used to determine 
# which model provided more accurate classifications. Logistic regression did a 
# better job here (higher macro average prevision, recall, and F1 score, and 
# lower misclassfication rates overall), although there is room for improvement 
# in the model (test error rate is still quite high).
