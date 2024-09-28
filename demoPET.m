clear all
close all

addpath('~/git/reconct/reconAlgos/')
addpath('~/git/reconct/ressources/')







%% loading phantom data
xcat = load('./XCAT/XCAT2D_PETCT.mat') ;

mu_511 = xcat.mu_511 ;
x_gt = xcat.pet ;

N = size(x_gt,1) ;
param.dimImage = N ;
param.x_gt = x_gt ;
pix_size = 1 ;

figure(2)
imagesc(x_gt)  ; colormap hot ; axis image ; set(gca,'XTick',[],'YTick',[]) ;
title('True radioactivity image')
pause(0.1)




%% preparing PET scan
vol_geom = astra_create_vol_geom(N, N);
% parralel beam
angles_pet = 0:0.03:pi ;
detector_width = 1 ;

proj_geom_pet = astra_create_proj_geom('parallel', detector_width, N,angles_pet);
proj_id = astra_create_projector('linear', proj_geom_pet, vol_geom);




FWHM = 5 ;
sigma_mm = FWHM/2.3555 ;
sigma_pet = sigma_mm/pix_size ;

nPSF = round(N/20) ;
if (mod(nPSF,2)==0)
    h = fspecial('gaussian',[nPSF-1 nPSF-1],sigma_pet) ;
else
    h = fspecial('gaussian',[nPSF nPSF],sigma_pet) ;
end


param.attn = exp(-astra_create_sino2(conv2(mu_511,h,'same'),proj_id)) ;

P = @(x) astra_create_sino2(conv2(x,h,'same'),proj_id); 
PT = @(y) conv2(astra_create_backprojection2(y,proj_id),h,'same') ; 
param.P = P ;
param.PT = PT ;


%% data aquisition

param.tau = 1 ;
param.attn = ones(length(angles_pet),N) ;
param.bckg_pet = 0.0001  ;

ybar = param.tau*param.attn.*P(x_gt)  +  param.bckg_pet  ;
y = poissrnd(ybar) ;
sinogram_pet = param.tau*P(x_gt);

%% reconstruction
param.n_iter = 500 ;
%param.beta_prior = 1 ;
% param.method = 'EM'  ;
% param.prior = 'quadratic' ;
param.beta_prior = 0.05 ;
param.prior = 'Huber' ;
param.delta_huber = 1 ;

x = reconPET_EM (y,param) ;


%% wrappers

function y=astra_create_sino2(x, proj_id)
    [~,y]=astra_create_sino(x,proj_id) ;
end
 

function y=astra_create_backprojection2(x, proj_id)
    [~,y]=astra_create_backprojection(x,proj_id) ;
end
