function x = reconCT_CP2(y,param)


A = param.A ;
AT = param.AT ;


b = log(param.I ./ (y - param.bckg)) ;
b(y - param.bckg<=0) = 0 ;
w = (y - param.bckg).^2./y ;
w(y - param.bckg<=0) = 0 ;



N = param.dimImage ;

beta = param.beta_prior ;
theta = param.theta ;


switch param.prior
    case 'TVl1'
        H = @(x)diff_operator2D (x,'standard','-') ;
        HT = @(x)diff_back2D (x,'standard','-') ;
    case 'TVl2'
        H = @(x)compute_grad(x,'-') ;
        HT = @(x)compute_grad_back(x,'-') ;
end


if isempty(param.L)
    L = computeLipschitz(param) ;
else
    L = param.L ;
end


%% Reconstruction
sigma = param.sigma ;
tau = param.tau ;

sigmatau = sigma*tau ;
sigma = sigma/(sqrt(sigmatau)*L) ;
tau = tau/(sqrt(sigmatau)*L) ;

sigma=0.99*sigma ;
tau=0.99*tau ;



x = zeros(N,N) ;
p = zeros(size(b)) ;
q = zeros(size(H(x))) ;
xbar = x ;



for i = 1 : param.n_iter 
    
    imagesc(x) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
    title(['TV CP2, iteration ',num2str(i)])
    pause(0.1)
    
    p_temp = p + sigma*A(xbar) ;
    p = (p_temp - sigma*b)./(1+sigma./w) ;   % division par w pour la norme |.|_w
    
    q_temp = q + sigma*H(xbar) ;

    switch param.prior
        case 'TVl1'
            q = sign(q_temp).*min(abs(q_temp),beta) ;
        case 'TVl2'
            normQ = sqrt(q_temp(:,:,1).^2 + q_temp(:,:,2).^2) ;
            q = min(normQ,beta).*(q_temp./normQ) ;
            q(isnan(z)) = 0 ;
    end

    x_old = x ;
    x = x_old - tau*(HT (q) + AT(p)) ; % grad' = -div !
    x = x.*(x>0) ;
    
    xbar = x + theta*(x-x_old) ;
    
end    
    
    
    
    
    
    
    
    
    