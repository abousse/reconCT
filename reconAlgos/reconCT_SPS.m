function x = reconCT_SPS(y,param)


A = param.A ;
AT = param.AT ;

if sum(param.bckg(:)==0)
    warning('it is advised to use a non-zero background for SPS')
end    



N = param.dimImage ;



H = @(x)diff_operator2D (x,'sqrt','-') ;
HT = @(x)diff_back2D (x,'sqrt','-') ;
absH = @(x)diff_operator2D (x,'sqrt','+') ;
absHT = @(x)diff_back2D (x,'sqrt','+') ;



%D = backProj(w.*forwardProj(ones(paramRecon.imSize),paramProj),paramProj) ;

if strcmp(param.prior,'quadratic') 
   D_reg = absHT(absH(ones(N,N))) ;
end

projOnes = A(ones(N,N)) ;
x = zeros(N,N) ;
for k = 1 : param.n_iter
    
    proj = A(x) ;
    C = makeC(proj,param.I,y,param.bckg) ;
    D = AT(C.*projOnes) ;
    [~,gradProj,~] = L(proj,param.I,y,param.bckg) ;
    
    l = proj - gradProj./C ;
    
    grad = AT(C.*(proj - l)) ;
    x_rec = x - grad./D ;
  

    switch param.prior
        case 'Huber'
            diff_x = diff_operator2D (x,'ones','-') ;
            [~,psi1]= huber(diff_x,param.delta_huber) ;
            c = psi1./diff_x ;
            c(diff_x==0) = 1 ;
            D_reg = absHT(c.*absH(ones(N,N))  ) ;
            x_reg = x- HT(c.*H(x))./D_reg;
        case 'quadratic'
            x_reg = x - HT (H (x))./D_reg ;
            
    end


    % compute the miminum of |x-x_rec|²_D + beta*|x-x_reg|²_D_reg
    x =  (D.*x_rec + param.beta_prior*D_reg.*x_reg)./(D + param.beta_prior*D_reg) ;
    x = x.*(x>0) ;
    
    
    figure(1)
    imagesc(x)  ; colormap gray ; axis image ; set(gca,'XTick',[],'YTick',[]) ;
    title(['SPS, iteration ',num2str(k)])
    pause(0.1)

    

end

end


function [h0,h1,h2] = L(l,b,y,r)

h0 = (b*exp(-l) + r ) - y.*log(b*exp(-l) + r ) ;
h1 = -b*exp(-l) + y.*b.*exp(-l)./(b.*exp(-l) + r ) ;
h2 = b*exp(-l) - y.*r.*b.*exp(-l)./ (b.*exp(-l) + r ).^2 ;

end


function C = makeC(l_old,b,y,r)


% cf Erdogan and Fessler TMI 1999
[h00,~,h02] = L(0,b,y,r) ;
[h0,h1,~] = L(l_old,b,y,r) ;

C1 = (l_old>0).*max(2.*(h00 - h0 + h1.*l_old)./l_old.^2,0)  ;
C1(isnan(C1)) = 0 ;
C2 = (l_old==0).*max(h02,0) ;

% figure(1)
% imagesc(C1')  ; colormap gray ; axis image ; set(gca,'XTick',[],'YTick',[]) ; title('C1')
% figure(2)
% imagesc(C2')  ; colormap gray ; axis image ; set(gca,'XTick',[],'YTick',[]) ; title('C2')

C = C1 + C2 + eps;


end