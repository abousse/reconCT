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


param.FWHM = 5 ; % mm
param.FWHM_TOF = 50 ; % mm
param.phi = 0:0.01:pi ;

param.voxsize = 1 ; % mm
param.nPSF = round(N/5) ;
param.isTOF = 1 ;
param.useGPU = 1 ;

P = @(x)pet_forwardproj(x,param) ;
PT = @(y)pet_backproj(y,param) ;

% this is to compute the attenuation coefficient
param_nonTOF = param ;
param_nonTOF.isTOF = 0 ;
proj_attn = pet_forwardproj(mu_511,param_nonTOF) ;
if param.isTOF == 1
    proj_attn = repmat( ...
        reshape(proj_attn,[N,1,length(param.phi) ] )...
        ,[1,N,1] )  ;
end
param.attn = exp(-proj_attn ) ;
A = @(x)pet_forwardproj(x,param_nonTOF) ;
AT = @(y)pet_backproj(y,param_nonTOF) ;



param.P = P ;
param.PT = PT ;
param.A = A ;
param.AT = AT ;

param.mu_init = mean(mu_511(:))*ones(N,N) ;
%param.mu_init = mu_511 ; % for testing
%% data aquisition

param.tau = 0.000001 ;
param.bckg_pet = 0.0001*param.tau  ;
ybar = param.tau*param.attn.*P(x_gt)  +  param.bckg_pet  ;
y = ybar ;
%y = poissrnd(ybar) ;
sinogram_pet = param.tau*P(x_gt);






%% reconstruction
param.n_iter = 500 ;
%param.beta_prior = 1 ;
% param.method = 'EM'  ;
% param.prior = 'quadratic' ;
param.beta_prior = 0.05 ;
param.prior = 'Huber' ;
param.delta_huber = 1 ;

%x = reconPET_EM (y,param) ;
[x,mu] = reconPET_MLAA (y,param) ;

%% wrappers


