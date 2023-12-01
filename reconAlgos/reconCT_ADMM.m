function x = reconCT_ADMM(y,param)


A = param.A ;
AT = param.AT ;

b = log(param.I ./ (y - param.bckg)) ; 
b(y - param.bckg<=0) = 0 ;
w = (y - param.bckg).^2./y ;
w(y - param.bckg<=0) = 0 ;

N = param.dimImage ;




x = zeros(N,N) ;



rho =  param.rho_init;


switch param.prior
    case 'TVl1'
        H = @(x)diff_operator2D (x,'standard','-') ;
        HT = @(x)diff_back2D (x,'standard','-') ;
        absH = @(x)diff_operator2D (x,'standard','+') ;
        absHT = @(x)diff_back2D (x,'standard','+') ;
    case 'TVl2'
        H = @(x)compute_grad(x,'-') ;
        HT = @(x)compute_grad_back(x,'-') ;
        absH = @(x)compute_grad(x,'+') ;
        absHT = @(x)compute_grad_back(x,'+') ;
end



z = H (x) ;
D_admm = absHT (absH(ones(N,N))) ;

D_rec = AT ( w.*A(ones(N,N)));
u = zeros(size(z)) ;

for k = 1 : param.n_iter 
  
    for l = 1 : param.n_inner_iter 
      
      
      
      x_rec = x -  AT ( w.*(A(x)-b))./D_rec ;
      Hx = H (x) ;
      g_admm = HT (Hx - (z-u)) ;
      
      x_admm = x - g_admm./D_admm ;
     
      x = (D_rec.*x_rec + rho*D_admm.*x_admm)./(D_rec + rho*D_admm) ;
      x = x.*(x>0) ;
      
      
    end
    
    z_old = z ;
    Hx = H (x) ;

    switch param.prior
        case 'TVl1'
            z = shrinkage(Hx + u,param.beta_prior/rho) ;
        case 'TVl2'
            z = softthres2D(Hx + u,param.beta_prior/rho) ;
    end
    S = rho*sqrt(sum(sum((HT(z-z_old )  ).^2))) ;
    
    u = u + Hx - z ;
    R = sqrt(sum(sum(sum((Hx - z).^2)))) ;
    
    
    if R>10*S
        rho =2*rho ;
        %disp(['rho = ',num2str(rho),' up'])
    elseif S>10*R
        rho = rho/2 ;
        %disp(['rho = ',num2str(rho),' down'])
    else
        %disp(['rho = ',num2str(rho),' fixed'])
    end
    
    
    imagesc(x) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
    title(['TV ADMM, iteration ', num2str(k)])
    pause(0.1)
    
    
end




end






function z = shrinkage(t,alpha)

% find the minimiser of 0.5*(t - z)^2  + alpha * abs(z)

z = (abs(t)>alpha).*( 1 - alpha./abs(t)).*t ;
z(isnan(z)) = 0 ;

end

function [z] = softthres2D(y, alpha)
    % min of 0.5*(Z1 - Y1)^2 + 0.5*(Z2 - Y2)^2 + alpha * sqrt(Z1^2 + Z2^2)
    
    y1 = y(:,:,1) ;
    y2 = y(:,:,2) ;
    
    normY1Y2 = sqrt(y1.^2 + y2.^2 ) ;

    M = max(normY1Y2 - alpha,0) ;

    z1 = M.*y1./normY1Y2 ;
    z2 = M.*y2./normY1Y2 ;


    z1(isnan(z1)) = 0 ; % this step is slow... how can it be speeded up?
    z2(isnan(z2)) = 0 ;
    
    z = zeros(size(y)) ;
    z(:,:,1) = z1 ;
    z(:,:,2) = z2 ;


end


