function L = computeLipschitz(param)

N = param.dimImage ; 


switch param.prior
    case 'TVl1'
        H = @(x)diff_operator2D (x,'standard','-') ;
        HT = @(x)diff_back2D (x,'standard','-') ;
    case 'TVl2'
        H = @(x)compute_grad(x,'-') ;
        HT = @(x)compute_grad_back(x,'-') ;
end


% cf Appendix A of Sidky et al., 2012
x = rand(N,N) ;

switch param.method
    case 'CP1'
        for k = 1 : 100
            x = HT (H(x)) ;
            x = x/sqrt(sum(x(:).^2)) ;
            s = sqrt(sum(sum(sum(H(x).^2)))) ;
        end
    case 'CP2'
        A = param.A ;
        AT = param.AT ;
        for k = 1 : 100
            x1 = H(x) ;
            x2 = A(x) ;
            x = HT (x1) + AT(x2) ;
            x = x/sqrt(sum(x(:).^2)) ;
            s = sqrt(sum(sum(sum(H(x).^2)))   +   sum(sum(A(x).^2))   ) ;
        end
end

L = s ;