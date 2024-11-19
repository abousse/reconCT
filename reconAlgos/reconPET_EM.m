function x = reconPET_EM (y,param)

P = param.P ;
PT = param.PT ;

p = PT(param.attn) ;


%R = @(x)(x./(param.tau*p)).*PT (param.tau*param.attn.*y./(param.tau*param.attn.*P(x) + param.bckg_pet)) ;

H = @(x)diff_operator2D (x,'sqrt','-') ;
HT = @(x)diff_back2D (x,'sqrt','-') ;
N = param.dimImage ;
x = ones(N,N) ;





absH = @(x)diff_operator2D (x,'sqrt','+') ;
absHT = @(x)diff_back2D (x,'sqrt','+') ;
C = absHT(absH(ones(N,N))) ;
S = @(x)(x - HT(H(x))./C) ;

%
diff = @(x)diff_operator2D (x,'ones','-') ;
psiprime = @(t)(t.*(abs(t)<=param.delta_huber) + ...
param.delta_huber.*(t>param.delta_huber) - param.delta_huber.*(t<-param.delta_huber) );



for q = 1 : param.n_iter
    Rx = R(x,y,P,PT,p,param) ;
    
    
    switch param.prior
        case 'none'
            x = Rx ;
            
            imagesc(x) ; axis image ; colormap hot
            title(['EM',num2str(q)])
            pause(0.1)
            
        case 'quadratic'
            Sx = S(x) ;
            x = 2*param.tau*p.*Rx./ ( (param.tau*p - param.beta_prior*C.*Sx) + ...
            sqrt( (param.tau*p - param.beta_prior*C.*Sx).^2 + 4*param.beta_prior*param.tau*C.*p.*Rx )) ;
            imagesc(x) ; axis image ; colormap hot
            title(['EM + quadratic penalty, iteration, ',num2str(q)])
            pause(0.1)
        case 'Huber'  
            diff_x = diff(x) ;
            c = psiprime(diff_x)./diff_x ;
            c(diff_x==0) = 1 ;
            C = absHT(c.*absH(ones(N,N))) ;
            Tx = x - HT(c.*H(x))./C;
            x = 2*param.tau*p.*Rx./ ( (param.tau*p - param.beta_prior*C.*Tx) +  ...
                sqrt( (param.tau*p - param.beta_prior*C.*Tx).^2 + 4*param.beta_prior*param.tau*C.*p.*Rx)) ;
            imagesc(x) ; axis image ; colormap hot
            title(['EM + Huber penalty, iteration, ',num2str(q)])
            pause(0.1)
    end
    
        
    
    
end


%R = @(x)(x./(param.tau*p)).*PT (param.tau*param.attn.*y./(param.tau*param.attn.*P(x) + param.bckg_pet)) ;

function x = R(x,y,P,PT,p,param) 
    
    ybar = param.tau*param.attn.*P(x) + param.bckg_pet ;
    ratio = y./ybar ;
    ratio(isnan(ratio)) = 0 ;
    
    x = (x./(param.tau*p)).*PT (param.tau*param.attn.*ratio) ;

end




end


