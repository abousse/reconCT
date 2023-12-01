function x = reconCT_PWLS (y,param)

A = param.A ;
AT = param.AT ;

n = param.dimImage ;
n_iter = param.n_iter ;

x = zeros(n,n) ;

b = log(param.I ./ (y - param.bckg)) ;
b(y - param.bckg<=0) = 0 ;
w = (y - param.bckg).^2./y ;
w(y - param.bckg<=0) = 0 ;
D_rec = AT (w.*A(ones(n,n))) ;





H = @(x)diff_operator2D (x,'sqrt','-') ;
HT = @(x)diff_back2D (x,'sqrt','-') ;
absH = @(x)diff_operator2D (x,'sqrt','+') ;
absHT = @(x)diff_back2D (x,'sqrt','+') ;


if strcmp(param.prior,'quadratic') 
   D_reg = absHT(absH(ones(n,n))) ;
end

for k = 1 : n_iter
    
    x_rec = x - AT (w.*(A(x)-b))./D_rec ;
    
    switch param.prior
        case 'Huber'
            diff_x = diff_operator2D (x,'ones','-') ;
            [~,psi1]= huber(diff_x,param.delta_huber) ;
            c = psi1./diff_x ;
            c(diff_x==0) = 1 ;
            D_reg = absHT(c.*absH(ones(n,n))  ) ;
            x_reg = x- HT(c.*H(x))./D_reg;
        case 'quadratic'
            x_reg = x - HT (H (x))./D_reg ;
            
    end
    x = (D_rec.*x_rec + param.beta_prior*D_reg.*x_reg)./(D_rec+ param.beta_prior*D_reg) ;
    
    x(x<0) = 0 ;
    imagesc(x) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
    
    title(['PWLS, iteration ',num2str(k)])
    pause(0.1)
    
end

end






