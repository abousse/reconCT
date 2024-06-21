function [x1,x2] = reconPETCT_QPLS(y1,y2,param) 


N = param.dimImage ;




x1 = zeros(N,N) ;
x2 = ones(N,N) ;
x1_vec = x1(:) ;
x2_vec = x2(:) ;

opts.printEvery = 1 ;
opts.verbose = 1 ;
opts.m = 9 ;
opts.factr = 1e-7 ;

switch param.pls_method
    
    case '2var'
        
        lb = zeros(N*N,1) ;
        ub = 1e5*ones(N*N,1) ;
        
        for i = 1 : param.n_iter
            
            opts.maxIts = param.n_inner_iter_ct ;
            
            opts.x0 = x1_vec ;
            CTloss1var = @(x1_vec)CTloss(x1_vec,x2_vec,y1,param) ;
            [x1_vec,~,~] = lbfgsb(CTloss1var, lb, ub, opts) ;
            x1 = reshape(x1_vec,N,N) ;
            
            opts.maxIts = param.n_inner_iter_pet ;
            x2_vec = x2 (:);
            opts.x0 = x2_vec ;
            PETloss1var = @(x2_vec)PETloss(x1_vec,x2_vec,y2,param) ;
            [x2_vec,~,~] = lbfgsb(PETloss1var, lb, ub, opts) ;
            x2 = reshape(x2_vec,N,N) ;
            
            figure(1)
            imagesc(x1) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
            figure(2)
            imagesc(x2) ; axis image ; colormap hot ; set(gca,'XTick',[],'YTick',[]) ;
            pause(0.1)
            
        end
        
    case '1var'
        
        x_vec = [x1_vec;x2_vec] ;
        lb = zeros(2*N*N,1) ;
        ub = 1e5*ones(2*N*N,1) ;
        opts.x0 = x_vec ;
        opts.maxIts = param.n_iter ;
        
        PETCTloss1var = @(x_vec)PETCTloss(x_vec,y1,y2,param) ;
        [x_vec,~,~] = lbfgsb(PETCTloss1var, lb, ub, opts) ;
        
        x1_vec = x_vec(1:N*N) ;
        x2_vec = x_vec(N*N+1:end) ;
        x1 = reshape(x1_vec,N,N) ;
        x2 = reshape(x2_vec,N,N) ;
        
        figure(1)
        imagesc(x1) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
        figure(2)
        imagesc(x2) ; axis image ; colormap hot ; set(gca,'XTick',[],'YTick',[]) ;
        pause(0.1)
        
end











end


function [f,g] = PETCTloss(x_vec,y1,y2,param)
    
    N = param.dimImage ;
    x1_vec = x_vec(1:N*N) ;
    x2_vec = x_vec(N*N+1:end) ;
    
    
    [f_ct,g_ct] = CTwls(x1_vec,y1,param) ;
    [f_pet,g_pet] = PETll(x2_vec,y2,param) ;
    
    
    im{1} = reshape(x1_vec,N,N) ;
    im{2} = reshape(x2_vec,N,N) ;
    
    
    
    [f_gpls, g_gpls] = JR_QPLS(param.beta_pls,im) ;
    
    f = f_ct/param.beta_prior1 + f_pet/param.beta_prior2 +  0*f_gpls ;
    g = [ g_ct/param.beta_prior1 ; g_pet/param.beta_prior2  ] + 0*g_gpls ;
    
end



function [f,g] = CTloss(x1_vec,x2_vec,y1,param)


N = param.dimImage ;
[f_ct,g_ct] = CTwls(x1_vec,y1,param) ;


x1 = reshape(x1_vec,N,N) ;
x2 = reshape(x2_vec,N,N) ;


im{1} = x1 ;
im{2} = x2 ;

[f_gpls, g_gpls] = JR_QPLS(param.beta_pls,im) ;
g_gpls = g_gpls(1:N*N) ;

f = f_ct + param.beta_prior1*f_gpls ;
g = g_ct + param.beta_prior1*g_gpls ;

end

function [f,g] = PETloss(x1_vec,x2_vec,y2,param)


N = param.dimImage ;
x1 = reshape(x1_vec,N,N) ;
x2 = reshape(x2_vec,N,N) ;

[f_pet,g_pet] = PETll(x2_vec,y2,param) ;


im{1} = x1 ;
im{2} = x2 ;

[f_gpls,g_gpls] = JR_QPLS(param.beta_pls,im) ;
g_gpls = g_gpls(N*N+1:end) ;
% g_gpls_im = reshape(g_gpls,N,N) ;
% 
% figure(777)
% imagesc(g_gpls_im) ; axis image ; pause(0.1)

f = f_pet + param.beta_prior2*f_gpls ;
g = g_pet + param.beta_prior2*g_gpls ;


end


function [f_ct,g_ct] = CTwls(x1_vec,y1,param)

A = param.A ;
AT = param.AT ;

b = log(param.I ./ (y1 - param.bckg_ct)) ;
b(y1 - param.bckg_ct<=0) = 0 ;
w = (y1 - param.bckg_ct).^2./y1 ;
w(y1 - param.bckg_ct<=0) = 0 ;

N = param.dimImage ;
x1 = reshape(x1_vec,N,N) ;

Ax1 = A(x1) - b;
f_ct = 0.5*sum(sum(w.*(Ax1-b).^2)) ;
g_ct = AT(w.*(Ax1-b)) ; g_ct = g_ct(:) ;
    
end


function [f_pet,g_pet] = PETll(x2_vec,y2,param)

    P = param.P ;
    PT = param.PT ;
    N = param.dimImage ;
    x2 = reshape(x2_vec,N,N) ;
    
    y2bar = param.tau*param.attn.*P(x2) + param.bckg_pet ;

    f_pet = - sum(sum(y2.*log(y2bar) - y2bar)) ;
    g_pet = - param.tau*PT(param.attn.*(y2./y2bar - 1)) ; g_pet = g_pet(:) ;
    
end











