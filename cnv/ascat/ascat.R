#' @params d distance matrix
ascat.optParams <- function(d) {
	nropt = 0
	optima = list()
  
	for (i in 4:(dim(d)[1]-3)) {
		for (j in 4:(dim(d)[2]-3)) {
			m = d[i,j]
			seld = d[(i-3):(i+3),(j-3):(j+3)]
			seld[4,4] = max(seld)
			if(min(seld) > m) {
				psi = as.numeric(rownames(d)[i])
				rho = as.numeric(colnames(d)[j])
				
				nropt = nropt + 1
				optima[[nropt]] = c(psi, rho);
			}
		}
	}
	optima
}
