clear all
close all

addpath('./reconAlgos/')
addpath('./ressources/')


xcat = load('./XCAT/XCAT_PETCT.mat') ;


mu_120 = xcat.mu_120 ;
slice = 13 ;
pix_size = 1 ;

%% loading phantom data
x_gt = mu_120(:,:,slice)';
N = size(x_gt,1) ;
param.dimImage = N ;

figure(1)
imagesc(x_gt)  ; colormap gray ; axis image ; set(gca,'XTick',[],'YTick',[]) ;
title('True attenuation image')
pause(0.1)




%% preparing scanner

%angles = 0:0.02:2*pi ;
angles = 0:0.4:2*pi ;



% realistic fan-beam
det_width = 1.2/pix_size;
det_count = 750 ;
source_origin =  600/ pix_size;
origin_det = 600 / pix_size ;
vol_geom = astra_create_vol_geom(N, N);
proj_geom = astra_create_proj_geom('fanflat', det_width, det_count, angles, source_origin, origin_det);
proj_id = astra_create_projector('line_fanflat', proj_geom, vol_geom);

% parralel beam
% detector_width = 1 ;
% vol_geom = astra_create_vol_geom(N, N);
% proj_geom = astra_create_proj_geom('parallel', detector_width, N,angles);
% proj_id = astra_create_projector('linear', proj_geom, vol_geom);



A = @(x) astra_create_sino2(x,proj_id); 
AT = @(y) astra_create_backprojection2(y,proj_id); 

param.A = A ;
param.AT = AT ;

%% data aquisition
sinogram = A(x_gt);

param.I = 45000 ; % intensity

%param.I = 3e5 ; % intensity

param.bckg = 0  ;


ybar = param.I*exp(-sinogram) + param.bckg ;
%y = poissrnd(ybar) ;
y = ybar ;

b = log(param.I ./ (y - param.bckg)) ;
b(y - param.bckg<=0) = 0 ;

% imagesc(b) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
% daspect([1 0.5 2])
% %daspect([1 0.025 40])
% 
% fileName = ['sino_lowdose.png'] ;
%     exportgraphics(gcf,fileName,...
%         'BackgroundColor','none','Resolution',300)
    
    


%% PWLS
param.method = 'PWLS' ;
param.prior = 'quadratic' ;

param.beta_prior = 0 ; 
param.n_iter = 200 ;

%param.beta_prior = 5e5 ; 
%param.beta_prior = 8e3 ; 
% param.beta_prior = 0 ; 
param.n_iter = 500 ;


% param.method = 'PWLS' ;
% param.prior = 'Huber' ;
% param.delta_huber = 0.001 ;
param.delta_huber = 0.0005 ;
%param.beta_prior = 7e5 ;
param.beta_prior = 2e4 ;
% param.n_iter = 600 ;
<<<<<<< HEAD
% 
figure(1)
x_pwls = reconCT (y, param) ;


%fileName = ['reco_normal.png'] ;
fileName = ['reco_sparse.png'] ;
imagesc(x_pwls) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
exportgraphics(gca,fileName,'Resolution',300)

return


figure(1)
x_pwls = reconCT (y, param) ;

imagesc(x_pwls,[0,0.025]) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
fileName = ['recon_hub.png'] ;
   exportgraphics(gcf,fileName,...
       'BackgroundColor','none','Resolution',300)





%% LBFGS

% param.method = 'LBFGS' ;
% param.prior = 'quadratic' ;
% param.beta_prior = 5e5 ; 
% param.n_iter = 300 ;
% 
% x_lbfgs = reconCT(y, param) ;
% 
% figure(2)
% imagesc(x_lbfgs) ; axis image ; colormap gray
% title('LBFGS')
% pause(0.1)

%% SPS

% param.method = 'SPS' ;
% param.prior = 'quadratic' ;
% param.beta_prior = 5e5 ; 
% param.n_iter = 1000 ;

% param.method = 'SPS' ;
% param.prior = 'Huber' ;
% param.delta_huber = 0.001 ;
% param.beta_prior = 7e5 ;
% param.n_iter = 1000 ;
% 
% figure(3)
% x_sps = reconCT (y, param) ;




%% TV CP1




param.method = 'CP1' ;
param.prior='TVl1' ;
param.L = computeLipschitz(param) ;

param.beta_prior = 1.5e2 ; % for l1
%param.beta_prior = 3e2 ; % for l1
% param.beta_prior = 1e3 ; % for l2
param.theta = 1 ; 
param.sigma = 1e8 ;
param.tau=1 ;
param.n_iter = 1200 ;
param.n_inner_iter = 3 ;
 
figure(4)
x_cp1 = reconCT(y,param)  ;


imagesc(x_cp1,[0,0.025]) ; axis image ; colormap gray ; set(gca,'XTick',[],'YTick',[]) ;
fileName = ['recon_cp1.png'] ;
    exportgraphics(gcf,fileName,...
        'BackgroundColor','none','Resolution',300)
    



%% TV CP2

% param.method = 'CP2' ;
% param.prior='TVl1' ;
% param.L = computeLipschitz(param) ;
% param.beta_prior = 3e2 ; 
% % param.beta_prior = 1e3 ; % for l2
% param.theta = 1 ; 
% param.sigma = 1e9 ;
% param.tau=1 ;
% param.n_iter = 5000 ;
% 
% figure(5)
% x_cp2 = reconCT(y,param)  ;

%% TV ADMM

% param.method = 'ADMM' ;
% param.prior='TVl1' ;
% param.beta_prior = 3e2 ; 
% % param.beta_prior = 1e3 ; % for l2
% param.n_iter = 5000 ;
% param.n_inner_iter = 10 ;
% param.rho_init = 5000 ;
% 
% figure(6)
% x_admm = reconCT(y,param)  ;





%% wrapper

function y=astra_create_sino2(x, proj_id)
    [~,y]=astra_create_sino(x,proj_id) ;
end
 

function y=astra_create_backprojection2(x, proj_id)
    [~,y]=astra_create_backprojection(x,proj_id) ;
end
 