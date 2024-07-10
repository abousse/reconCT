function [x1,x2,scores] = reconPETCT_QPLS(y1,y2,param) 


N = param.dimImage ;




x1 = zeros(N,N) ;
x2 = ones(N,N) ;
x1_vec = x1(:) ;
x2_vec = x2(:) ;

opts.printEvery = 0 ;
opts.verbose = 0 ;
opts.m = 9 ;
opts.factr = 1e-7 ;

psnr_ct = zeros(1,param.n_iter) ;
ssim_ct = zeros(1,param.n_iter) ;

psnr_pet = zeros(1,param.n_iter) ;
ssim_pet = zeros(1,param.n_iter) ;

switch param.pls_method
    
    case '2var'
        
        lb1 = zeros(N*N,1) ;
        ub1 = 1e5*ones(N*N,1) ;
        
        lb2 = 0.00000000001*ones(N*N,1) ;
        ub2 = 1e5*ones(N*N,1) ;

        for i = 1 : param.n_iter
            
            opts.maxIts = param.n_inner_iter_ct ;
            
            opts.x0 = x1_vec ;
            CTloss1var = @(x1_vec)CTloss(x1_vec,x2_vec,y1,param) ;
            [x1_vec,~,~] = lbfgsb(CTloss1var, lb1, ub1, opts) ;
            x1 = reshape(x1_vec,N,N) ;
            
            opts.maxIts = param.n_inner_iter_pet ;
            x2_vec = x2 (:);
            opts.x0 = x2_vec ;
            PETloss1var = @(x2_vec)PETloss(x1_vec,x2_vec,y2,param) ;
            [x2_vec,~,~] = lbfgsb(PETloss1var, lb2, ub2, opts) ;
            x2 = reshape(x2_vec,N,N) ;
            
            figure(1)
            
            ax1=subplot(3,2,1) ;
            imagesc(param.x1_gt) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
            ax2=subplot(3,2,2) ;
            imagesc(param.x2_gt) ; axis image ; colormap hot ; set(gca,'XTick',[],'YTick',[]) ;
            
            ax3=subplot(3,2,3);
            imagesc(x1,[0,max(param.x1_gt(:))]) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
            ax4=subplot(3,2,4);
            imagesc(x2,[0,max(param.x2_gt(:))]) ; axis image ; colormap hot ; set(gca,'XTick',[],'YTick',[]) ;
            
            colormap(ax1,gray)
            colormap(ax2,hot)
            colormap(ax3,gray)
            colormap(ax4,hot)
            
            
            
            
            
            psnr_ct(i) = psnr(x1,param.x1_gt,max(param.x1_gt(:))) ; 
            ssim_ct(i) = ssim(x1,param.x1_gt) ; 
            
            psnr_pet(i) = psnr(x2,param.x2_gt,max(param.x2_gt(:))) ; 
            ssim_pet(i) = ssim(x2,param.x2_gt) ; 

            subplot(3,2,5)
            hold on
            plot(psnr_ct(i),ssim_ct(i),'*','MarkerEdgeColor',[i/param.n_iter 0.5 1-i/param.n_iter]) ; xlabel('CT PSNR') ; ylabel('CT SSIM') 
            hold off
            
            subplot(3,2,6)
            hold on
            plot(psnr_pet(i),ssim_pet(i),'*','MarkerEdgeColor',[i/param.n_iter 0.5 1-i/param.n_iter]) ; xlabel('PET PSNR') ; ylabel('PET SSIM') 
            hold off
            
            pause(0.1)
           
        end
        
        scores.psnr_ct = psnr_ct ;
        scores.ssim_ct = ssim_ct ;
        scores.psnr_pet = psnr_pet ;
        scores.ssim_pet = ssim_pet ;
        
        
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
    
    f = f_ct/param.beta_prior1 + f_pet/param.beta_prior2 +  f_gpls ;
    g = [ g_ct/param.beta_prior1 ; g_pet/param.beta_prior2  ] + g_gpls ;
    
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

Ax1 = A(x1) ;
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
    ratio = y2./y2bar ; ratio(ratio==0) = 0 ;
    g_pet = - param.tau*PT(param.attn.*(ratio - 1)) ; g_pet = g_pet(:) ;
    
end











