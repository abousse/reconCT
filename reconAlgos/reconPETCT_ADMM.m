function [x1,x2] = reconPETCT_ADMM(y1,y2,param) 


A = param.A ;
AT = param.AT ;

b = log(param.I ./ (y1 - param.bckg_ct)) ; 
b(y1 - param.bckg_ct<=0) = 0 ;
w = (y1 - param.bckg_ct).^2./y1 ;
w(y1 - param.bckg_ct<=0) = 0 ;

N = param.dimImage ;

x1 = zeros(N,N) ;
x2 = ones(N,N) ;

P = param.P ;
PT = param.PT ;

rho =  param.rho_init;

switch param.prior
    case 'JTVl1'
        H = @(x)diff_operator2D (x,'standard','-') ;
        HT = @(x)diff_back2D (x,'standard','-') ;
        absH = @(x)diff_operator2D (x,'standard','+') ;
        absHT = @(x)diff_back2D (x,'standard','+') ;
    case 'JTVl2'
        H = @(x)compute_grad(x,'-') ;
        HT = @(x)compute_grad_back(x,'-') ;
        absH = @(x)compute_grad(x,'+') ;
        absHT = @(x)compute_grad_back(x,'+') ;
end

z1 = H (x1) ;

D_admm = absHT (absH(ones(N,N))) ;
D_rec = AT ( w.*A(ones(N,N)));
u1 = zeros(size(z1)) ;

z2 = H (x2) ;
u2 = zeros(size(z2)) ;


p = param.tau*PT(param.attn) ;

for k = 1 : param.n_iter 
  
    for l = 1 : param.n_inner_iter_ct 
      
      x1_rec = x1 -  AT ( w.*(A(x1)-b))./D_rec ;
      Hx1 = H (x1) ;
      g1_admm = HT (Hx1 - (z1-u1)) ;
      x1_admm = x1 - g1_admm./D_admm ;
     
      x1 = (param.gamma1*D_rec.*x1_rec + rho*D_admm.*x1_admm)./(param.gamma1*D_rec + rho*D_admm) ;
      x1 = x1.*(x1>0) ;
      
    end
    
    for l = 1 : param.n_inner_iter_pet 
      
      y2bar = param.tau*param.attn.*P(x2)  +  param.bckg_pet  ;
      ratio = y2./y2bar ;
      ratio(isnan(ratio)) = 0 ;
      
      bproj = param.tau*PT(param.attn.*ratio) ;
      x2_em = x2.*bproj./p ;
      
      Hx2 = H (x2) ;
      g2_admm = HT (Hx2 - (z2-u2)) ;
      x2_admm = x2 - g2_admm./D_admm ;
      
      
      x2 = mergeEMandPrior(x2_em,x2_admm,rho*D_admm,param.gamma2*p) ;
      %x2 =x2_em ; 
      
    end
    
    figure(666)
    imagesc(x1) ; axis image ;  colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
    title(['x1, iteration ', num2str(k)])
    figure(777)
    imagesc(x2) ; axis image ;  colormap hot ; set(gca,'XTick',[],'YTick',[]) ;
    title(['x2, iteration ', num2str(k)])
    pause(0.1)
    
    
    
    z1_old = z1 ;
    Hx1 = H (x1) ;
    
    z2_old = z2 ;
    Hx2 = H (x2) ;

    switch param.prior
        case 'TVl1'
            %[z1,z2] = softthres2D(Hx1 + u1, Hx2 + u2,param.beta_prior/rho) ; 
            [z1,z2] = softthres2D(Hx1 + u1, Hx2 + u2,1/rho) ; 
        case 'TVl2'
            %[z1,z2] = softthres4D(Hx1 + u1,Hx2 + u2,param.beta_prior/rho) ;
            [z1,z2] = softthres4D(Hx1 + u1,Hx2 + u2,1/rho) ;
    end
    S = rho*sqrt( sum(sum((HT(z1-z1_old )  ).^2))   +   sum(sum((HT(z2-z2_old )  ).^2))       ) ;
    
    u1 = u1 + Hx1 - z1 ;
    u2 = u2 + Hx2 - z2 ;
    
    R = sqrt(     sum(sum(sum((Hx1 - z1).^2)))  +  sum(sum(sum((Hx2 - z2).^2)))   ) ;
    
    
%     if R>10*S
%         rho =2*rho ;
%         disp(['rho = ',num2str(rho),' up'])
%     elseif S>10*R
%         rho = rho/2 ;
%         disp(['rho = ',num2str(rho),' down'])
%     else
%         disp(['rho = ',num2str(rho),' fixed'])
%     end
    
    
    
    
end






end


function [z1,z2] = softthres2D(y1,y2, alpha)
    % min of 0.5*(Z1 - Y1)^2 + 0.5*(Z2 - Y2)^2 + alpha * sqrt(Z1^2 + Z2^2)
    
    normY1Y2 = sqrt(y1.^2 + y2.^2 ) ;
    M = max(normY1Y2 - alpha,0) ;

    z1 = M.*y1./normY1Y2 ;
    z2 = M.*y2./normY1Y2 ;

    z1(isnan(z1)) = 0 ; % this step is slow... how can it be speeded up?
    z2(isnan(z2)) = 0 ;
    

end

function [z1,z2] = softthres4D(y1,y2, alpha)
    % min of 0.5*(Z1 - Y1)^2 + 0.5*(Z2 - Y2)^2 + alpha * sqrt(Z1^2 + Z2^2)
    
    y11 = y1(:,:,1) ;
    y12 = y1(:,:,2) ;
    
    y21 = y2(:,:,1) ;
    y22 = y2(:,:,2) ;
    
    normY1Y2 = sqrt(y11.^2 + y12.^2 + y21.^2 + y22.^2) ;

    M = max(normY1Y2 - alpha,0) ;

    z11 = M.*y11./normY1Y2 ;
    z12 = M.*y12./normY1Y2 ;
    z11(isnan(z11)) = 0 ; % this step is slow... how can it be speeded up?
    z12(isnan(z12)) = 0 ;
    
    z1 = zeros(size(y1)) ;
    z2 = zeros(size(y2)) ;
    z1(:,:,1) = z11 ;
    z1(:,:,2) = z12 ;
    
    z2(:,:,1) = z21 ;
    z2(:,:,2) = z22 ;


end











