function [x,mu] = reconPET_MLAA (y,param)


P = param.P ;
PT = param.PT ;
A = param.A ;
AT = param.AT ;


N = param.dimImage ;
x = ones(N,N) ;
mu = param.mu_init ;

A1 = A(ones(N,N)) ;

if param.isTOF 
   y_noTOF = squeeze(sum(y,2)) ;
else
   y_noTOF = y ; 
end

for q = 1 : param.n_iter
    
    
    % EM update for x
    attn = exp(-A(mu)) ;
    if param.isTOF 
        r_attn = repmat( ...
        reshape(attn,[N,1,length(param.phi) ] )...
        ,[1,N,1] )  ;
    else
        r_attn = attn ;
    end
    
    p = PT(r_attn) ;
    
    x = x./(param.tau*p).*PT (param.tau*r_attn.*y./(param.tau*r_attn.*P(x) + param.bckg_pet ) ) ;
    
    % MLTR update for mu
    
    Px = param.tau*P(x) ;  % the same Px can be used in the following EM update
    
    if param.isTOF 
        psi =  attn.*squeeze(sum(Px,2)) ; % sum over t
        s = squeeze(sum(param.bckg_pet,2)) ;
    else
        psi =  attn.*Px ;
        s = param.bckg_pet ;
    end
    
    grad = AT(psi.*(psi+s - y_noTOF)./(psi+s)) ;
    hess =  AT(A1.*(psi.^2)./(psi+s)) ;
    
    mu = mu + grad./hess ;   % eq (6) in  rezai TMI 2012 
    mu(mu<0) = 0 ;
    
    subplot(1,2,1)
    imagesc(x) ; axis image ; colormap hot
    title(['MLAA act, iteration, ',num2str(q)])
    
    subplot(1,2,2)
    imagesc(mu) ; axis image ; colormap copper
    title(['MLAA mu, iteration, ',num2str(q)])
    
    pause(0.1)
    
    
end


