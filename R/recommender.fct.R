#'@title Function that picks a number of nearest neighbor based on the numbers of trajectories and groups
#'
#'@param n number of trajectories
#'@param k number of groups
#'
recommender.fct <- function(n, k){
  return(max(4, min(8, floor(n / (2 * k)))))
}