## FDR helpers. fdr.od, iuq and fdr.q.perm are unchanged from cit 2.3.2; fdr.q.para has confidence limits (3.1.2);
## fdr.cit is generalised below.

# fdr function w/ overdispersion parameter
# In order to make CIs estimable, use the conservative approximation that at least 1 positve test was observed among permuted
fdr.od = function ( obsp, permp, pnm, ntests, thres, cl = 0.95, od = NA ) {
    z_ = qnorm(1 - (1 - cl)/2)
    pcount = rep(NA, length(permp))
    for (p_ in 1:length(permp)) {
        permp[[p_]][, pnm] = ifelse(permp[[p_]][, pnm] <= thres, 
            1, 0)
        pcount[p_] = sum(permp[[p_]][, pnm], na.rm = TRUE)
    }
    p = mean(pcount, na.rm = TRUE)/ntests
    e_vr = ntests * p * (1 - p)
    o_vr = var(pcount, na.rm = TRUE)
    if (is.na(od)) {
        od = o_vr/e_vr
        if (!is.na(od)) 
            if (od < 1) 
                od = 1
    }
    if (is.na(od)) od = 1
    nperm = length(permp)
    mo = ntests
    ro = sum(obsp <= thres)
    vp = sum(pcount)
    vp1 = vp
    rslt = rep(NA, 4)
    if (ro > 0) {
        if (vp == 0) 
            vp = 1
        mean.vp = vp / nperm
        fdr0 = mean.vp / ro
        pi0 = (mo - ro)/(mo - (vp/nperm))
        if( is.na(pi0) ) pi0 = 1
        if( pi0 < 0.5 ) pi0 = 0.5    # updated pi0 to limit its influence
        if( pi0 > 1 ) pi0 = 1
        fdr = fdr0 * pi0    # updated calculation of fdr to be robust to ro = mtests
        
        # variance of FDR
        mp = nperm * mo
        t1 = 1 / vp
        denom = mp - vp
        t2 = 1 / denom
        t3 = 1 / ro
        denom = ntests - ro
        if( denom < 1 ) denom = 1
        t4 = 1 /  denom
        s2fdr = (t1 + t2 + t3 + t4) * od
        ul = exp(log(fdr) + z_ * sqrt(s2fdr))
        ll = exp(log(fdr) - z_ * sqrt(s2fdr))
        
        rslt = c(fdr, ll, ul, pi0)
        rslt = ifelse(rslt > 1, 1, rslt)
        rslt = c(rslt, od, ro, vp1)
        names(rslt) = c( "fdr", "fdr.ll", "fdr.ul", "pi.0", "od", "s.obs", "s.perm" )
    }
    return(rslt)
} # End fdr.od


# function to combine q-values into an omnibus q-value that represents the intersection of alternative hypotheses and the union of null hypotheses
iuq = function( qvec ){
	qvec1 = 1 - qvec
	tmp = 1
	for( i in 1:length(qvec1) ) tmp = tmp * qvec1[ i ]
	qval = 1 - tmp
	return( qval )
} # End iuq

# wrapper function for fdr.od, gives q-values for input observed and permuted data
fdr.q.perm = function(obs.p, perml, pname, ntests, cl=.95, od=NA){
	# set q.value to minimum FDR for that p-value or larger p-values
	m = length(obs.p)
	new.order = order(obs.p)
	po = obs.p[new.order]
	qvals = rep(NA, m)
	for( tst in 1:m ){
		thresh = po[ tst ]
		thresh = ifelse( is.na(thresh), 1, thresh )
		thresh = ifelse( is.null(thresh), 1, thresh )
		if( thresh < 1){
			qvals[ tst ] = fdr.od(obs.p, perml, pname, ntests, thresh, cl=cl, od=od)[1]
			qvals[ 1:tst ] = ifelse( qvals[ 1:tst ] > qvals[ tst ], qvals[ tst ], qvals[ 1:tst ] )
		} else qvals[ tst ] = 1
	} # End tst loop
	qvals1 = qvals[order(new.order)]
	return( qvals1 )
} # End fdr.q.perm


# parametric version of the Millstein and Volfson (2013) tail-area FDR estimator: m*p replaces the permutation mean; gives q-values. Not used by fdr.cit.
fdr.q.para = function( pvals, ci = FALSE, cl = .95, od = 1 ){
	# set q.value to minimum FDR for that p-value or larger p-values
	z_ = qnorm( 1 - (1 - cl)/2 )
	m = length( pvals )
	new.order = order(pvals)
	po = pvals[new.order]
	qvals = matrix( NA, nrow=m, ncol=3 )      # q, lower and upper confidence limits
	for( tst in 1:m ){
		thresh = po[ tst ]
		if( thresh > .99 ) qvals[ tst, ] = 1
		if( thresh < 1 ){
			S = sum( pvals <= thresh )
			Sp = m * thresh
			prod1 = Sp / S
			prod2 = (1 - S/m) / (1 - Sp/m)
			prod2 = ifelse(is.na(prod2), .5, prod2)
			prod2 = ifelse(prod2 < .5, .5, prod2)
			prod2 = ifelse(prod2 > 1, 1, prod2)     # pi0 in [.5, 1], as in fdr.od (3.1.2)
			fdr = prod1 * prod2
			# variance of log FDR as in fdr.od without its permutation terms: m*thresh has no sampling error (3.1.2)
			s2fdr = ( 1/S + 1/max( m - S, 1 ) ) * od
			qvals[ tst, ] = exp( log( fdr ) + c( 0, -1, 1 ) * z_ * sqrt( s2fdr ) )
		} # End if thresh
		aa = qvals[ 1:tst, 1 ] > qvals[ tst, 1 ]
		for( k in 1:3 ) qvals[ 1:tst, k ] = ifelse( aa, qvals[ tst, k ], qvals[ 1:tst, k ] )
	} # End for tst
	qvals1 = qvals[ order(new.order), , drop=FALSE ]
	qvals1 = ifelse(qvals1 > 1, 1, qvals1)
	if( !ci ) return( qvals1[, 1 ] )
	return( data.frame( q = qvals1[, 1 ], q.ll = qvals1[, 2 ], q.ul = qvals1[, 3 ] ) )
} # End fdrpara



# compute FDR qvalues from output of cit.bp, cit.cp or cit.cox, organized in a list with each element the output for a specific test.
# Generalised from 2.3.2: uses whichever component p-values are present (cit.cox with test3 = FALSE has no test 3)
# and accepts the name p_TindLgvnG used by development versions for test 4.
fdr.cit = function( cit.perm.list, cl=.95, c1=NA ){

	all.pnms = c( "p_TassocL","p_TassocGgvnL","p_GassocLgvnT","p_LindTgvnG" )
	all.qnms = list( c("q.TaL", "q.ll.TaL", "q.ul.TaL"),
		c("q.TaGgvL", "q.ll.TaGgvL", "q.ul.TaGgvL"),
		c("q.GaLgvT", "q.ll.GaLgvT", "q.ul.GaLgvT"),
		c("q.LiTgvG", "q.ll.LiTgvG", "q.ul.LiTgvG") )
	cit.perm.list = lapply( cit.perm.list, function(x){
		x = as.data.frame( x )
		names(x)[ names(x) == "p_TindLgvnG" ] = "p_LindTgvnG"
		x
	} )
	present = all.pnms %in% names( cit.perm.list[[1]] )
	pnms = all.pnms[ present ]
	pnm.lst = all.qnms[ present ]

	nperm = nrow(cit.perm.list[[1]]) - 1
	if( nperm < 1 ) stop( "fdr.cit needs results from cit.cp, cit.bp or cit.cox run with n.perm > 0." )
	ntest = length( cit.perm.list )
	perml = vector('list', nperm )
	obs = as.data.frame(matrix( NA, nrow=0, ncol=ncol(cit.perm.list[[1]] ) ) )
	names(obs) = names( cit.perm.list[[1]] )
	for( i in 1:ntest ){
		obs[ i, ] = cit.perm.list[[ i ]][ 1, ]
		for( j in 1:nperm ){
			if( i == 1 ) perml[[ j ]] = obs[ 0, ]
			perml[[ j ]][ i, ] = cit.perm.list[[ i ]][ j+1, ]
		}
	}
	## missing component p-values (an unestimable test, e.g. a constant instrument) count as 1, observed and
	## permuted alike, so the test is not called and the rejection counts stay defined (3.1.1)
	isna = is.na( obs[, pnms, drop=FALSE ] )
	miss = which( rowSums( isna ) > 0 )
	if( length( miss ) ) warning( sprintf( "fdr.cit: %d test(s) with missing component p-values (%s) treated as p = 1 and not called.",
		length( miss ), paste( miss[ seq_len( min( 10, length( miss ) ) ) ], collapse=", " ) ), call.=FALSE )
	for( pnm in pnms ) obs[ is.na( obs[, pnm ] ), pnm ] = 1
	for( perm in 1:nperm ){
		for( pnm in pnms ) perml[[ perm ]][ is.na( perml[[ perm ]][, pnm ] ), pnm ] = 1
	}
	## set 0 p-values to 1e-16
	for( pnm in pnms ) obs[, pnm ] = ifelse( obs[, pnm ] < 1e-16, 1e-16, obs[, pnm ] )
	for( perm in 1:nperm ){
		for( pnm in pnms ) perml[[ perm ]][, pnm ] = ifelse( perml[[ perm ]][, pnm ] < 1e-16, 1e-16, perml[[ perm ]][, pnm ] )
	}

	fdrmat = as.data.frame( matrix( NA, nrow=0, ncol=4 + 3 * length(pnms) ) )
	names( fdrmat ) = c( "p.cit", "q.cit", "q.cit.ll", "q.cit.ul", unlist( pnm.lst ) )

	for( tst in 1:nrow(obs) ){
		for( pind in 1:length(pnms) ) {
			pname = pnms[ pind ]
			cutoff = obs[ tst, pname ]
			cutoff = ifelse( is.na(cutoff), 1, cutoff )
			cutoff = ifelse( is.null(cutoff), 1, cutoff )
			if( cutoff < 1){
				fdrmat[ tst, pnm.lst[[ pind ]]  ] = fdr.od(obs[, pname], perml, pname, nrow(obs), cutoff, cl=cl, od=c1)[ 1:3 ]
			} else fdrmat[ tst, pnm.lst[[ pind ]]  ] = c(1,1,1)
		}
	}

	fdrmat[ , pnms  ] = obs[, pnms ]
	fdrmat[ , pnms  ][ isna ] = NA                       # report missing p-values as missing

	# make each component q-value monotone in its p-value
	for( pind in 1:length(pnms) ){
		qn = pnm.lst[[ pind ]]
		op = order(fdrmat[ , pnms[ pind ] ])
		for(tst in 1:nrow(fdrmat)){
			aa = fdrmat[ op[1:tst], qn[1] ] > fdrmat[ op[tst], qn[1] ]
			for( q_ in qn ) fdrmat[ op[1:tst], q_ ] = ifelse( aa, fdrmat[ op[tst], q_ ], fdrmat[ op[1:tst], q_ ] )
		}
	}

	# q.cit on the calibrated scale (3.0.0). Each component p-value is mapped to its null
	# distribution function, estimated from the permuted p-values pooled over tests, so that a
	# common threshold u sits at the same null quantile for every component. For a test with
	# calibrated omnibus value u = max_k F_k(p_k), each component FDR is evaluated over the tests
	# with F_k(p_k) <= u, i.e. for the nested rejection regions {p.cit.cal <= u}, and combined by
	# the intersection-union product; the running minimum below then gives a q-value for p.cit.cal.
	cal = matrix( sapply( pnms, function( pname ){
		pp = sort( unlist( lapply( perml, function( x ) x[, pname ] ) ) )
		u = findInterval( obs[, pname ], pp ) / length( pp )
		ifelse( is.na(u), 1, u )
	} ), nrow=nrow(obs) )
	pcal = apply( cal, 1, max )
	for( tst in 1:nrow(obs) ){
		fdrmat[ tst, "p.cit" ] = obs[ tst, "p_cit" ]
		u = pcal[ tst ]
		if( u >= 1 ){ fdrmat[ tst, c("q.cit", "q.cit.ll", "q.cit.ul") ] = 1; next }
		cq = sapply( seq_along(pnms), function( k ){
			thr = max( obs[ cal[, k] <= u, pnms[ k ] ] )    # largest observed p_k with F_k(p_k) <= u
			r = fdr.od( obs[, pnms[ k ] ], perml, pnms[ k ], nrow(obs), thr, cl=cl, od=c1 )[ 1:3 ]
			ifelse( is.na(r), 1, r )
		} )
		fdrmat[ tst, "q.cit"  ] = iuq( cq[ 1, ] )
		fdrmat[ tst, "q.cit.ll"  ] = iuq( cq[ 2, ] )
		fdrmat[ tst, "q.cit.ul"  ] = iuq( cq[ 3, ] )
	}
	fdrmat[ , "p.cit.cal" ] = pcal

	op = order(fdrmat[ , "p.cit.cal" ])
	for(tst in 1:nrow(fdrmat)){
		aa = fdrmat[ op[1:tst], "q.cit" ] > fdrmat[ op[tst], "q.cit" ]
		fdrmat[ op[1:tst], "q.cit" ] = ifelse( aa, fdrmat[ op[tst], "q.cit" ], fdrmat[ op[1:tst], "q.cit" ] )
		fdrmat[ op[1:tst], "q.cit.ll" ] = ifelse( aa, fdrmat[ op[tst], "q.cit.ll" ], fdrmat[ op[1:tst], "q.cit.ll" ] )
		fdrmat[ op[1:tst], "q.cit.ul" ] = ifelse( aa, fdrmat[ op[tst], "q.cit.ul" ], fdrmat[ op[1:tst], "q.cit.ul" ] )
	}

	# sign check (3.1.0): sign_ind restricts the rejection region of the observed tests only. A test
	# whose signs disagree (sign_ind = 1) is not called; the permuted results and the component FDRs
	# ignore sign_ind, so q.cit for the other tests is the q-value of the region without the sign
	# restriction, an upper bound when sign-inconsistent tests are false discoveries.
	if( "sign_ind" %in% names( obs ) ){
		bad = obs[, "sign_ind" ] %in% 1
		fdrmat[ bad, c("q.cit", "q.cit.ll", "q.cit.ul", "p.cit.cal") ] = 1
		fdrmat[ , "sign_ind" ] = obs[, "sign_ind" ]
	}

	return( fdrmat )
} # End fdr.cit
