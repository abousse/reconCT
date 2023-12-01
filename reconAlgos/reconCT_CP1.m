function x = reconCT_CP1(y,param)  %x = recoCT_CP1(y,paramProj,paramRecon)



A = param.A ;
AT = param.AT ;

b = log(param.I ./ (y - param.bckg)) ; 
b(y - param.bckg<=0) = 0 ;
w = (y - param.bckg).^2./y ;
w(y - param.bckg<=0) = 0 ;

N = param.dimImage ;
n_iter = param.n_iter ;
n_inner_iter = param.n_inner_iter ;
% 


beta = param.beta_prior ;
theta = param.theta ;


x = rand(N,N) ;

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
xbar = x ;

switch param.prior
    case 'TVl1'
        z = zeros(size(H (xbar))) ;
    case 'TVl2'
        z = zeros(size(H (xbar))) ;
end

% diagonal preconditionner for 0.5*|Ax - b|²
D_rec = AT (w.*A(ones(N,N)));


for i = 1 : n_iter 
    
    imagesc(x) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
    title(['TV CP1, iteration ',num2str(i)])
    pause(0.1)
    
    % dual proximal
    x_old = x ;
    z_temp = z + sigma*H (xbar) ;
    switch param.prior
        case 'TVl1'
            z = sign(z_temp).*min(abs(z_temp),beta) ;
        case 'TVl2'    
            normZ = sqrt(z_temp(:,:,1).^2 + z_temp(:,:,2).^2) ;
            z = min(normZ,beta).*(z_temp./normZ) ;
            z(isnan(z)) = 0 ;
            
    end
        x_temp = x_old - tau*HT (z) ;
    % primal proximal:  minimisation of 0.5*|Ax - b|²_w + (0.5/tau)*|x - x_temp|²  
    for k = 1 : n_inner_iter
        x_rec = x -  AT (w.*(A(x)-b))./D_rec ;
        x = (D_rec.*x_rec + x_temp/tau)./(D_rec + 1/tau) ;
        x = x.*(x>0) ;
    end
    
    xbar = x + theta*(x-x_old) ;
    
    
end



end

















    
  
    




