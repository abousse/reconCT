function x = reconCT_LBFGS(y,param)

A = param.A ;
AT = param.AT ;


if sum(param.bckg(:)==0)
    warning('it is advised to use a non-zero background for LBFGS')
end    



N = param.dimImage ;

xvect_init = zeros(N,N) ;
xvect_init = xvect_init (:);
lb = zeros(size(xvect_init)) ;
ub = 1e5*ones(size(xvect_init)) ;

H = @(x)diff_operator2D (x,'sqrt','-') ;
HT = @(x)diff_back2D (x,'sqrt','-') ;

fullcost_1var = @(xvect)fullcost(xvect,y,A,AT,H,HT,param) ;

% % Options for L-BFGS-B
opts.maxIts = param.n_iter ;
opts.printEvery = 1 ;
opts.verbose = 1;
opts.m = 9 ;
opts.factr = 1e-7 ;
opts.x0 = xvect_init;

[xvect,~,~] = lbfgsb(fullcost_1var, lb, ub, opts) ;


 x = reshape(xvect,N,N) ;


return



function [f,g] = fullcost(xvect, y,A,AT,H,HT,param)
N = param.dimImage; 


[fd, gd] = log_lik(xvect, y, A,AT,param) ;
x = reshape(xvect, N,N);


switch param.prior
    case 'Huber'
        warning('L-BFGS not implemented for Huber. Switching to quadratic')
    case 'quadratic'
        
        fr = 0.5*sum(sum(sum(H (x).^2))) ;
        gr = HT(H(x)) ; gr = gr(:) ;
        
end




f = fd + param.beta_prior*fr ;
g = gd + param.beta_prior*gr ;


return




function [f,g] = log_lik(xvect,y,A,AT,param)
    N = param.dimImage;
    x = reshape(xvect,[N,N]) ;
    exp_attn = exp( - A(x) );
    ybar = param.I.*exp_attn +  param.bckg   ;

    f = y.*log(ybar) - ybar ;
    f = - sum(f(:)) ;

    ratio = y./ybar ;
    g =  AT(param.I.*exp_attn.*  (1 - ratio))  ;
    g(ybar==0) = 0 ;
    g = -g(:) ;
return







