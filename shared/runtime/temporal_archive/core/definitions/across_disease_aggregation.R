# Across-disease ratios use a common disease set and common weights.
# Apply again within every bootstrap/jackknife replicate; do not average ratios.
ratio_of_weighted_means <- function(numerator, denominator, weight) {
 stopifnot(length(numerator)==length(denominator),length(weight)==length(numerator),length(weight)>0,
           all(is.finite(numerator)),all(is.finite(denominator)),all(is.finite(weight)),all(weight>=0),sum(weight)>0)
 den<-sum(weight*denominator);stopifnot(is.finite(den),den!=0)
 sum(weight*numerator)/den
}
