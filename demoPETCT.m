clear all
close all

loc = '~/Nextcloud_UBO/Matlab/IP_31_1_015001_suppdata_1/matlab' ;
addpath([loc, '/methods']);
addpath([loc, '/MRI']);
addpath([loc, '/MRI/undersampling']);
addpath([loc, '/objectives']);
addpath([loc, '/penalties']);
addpath([loc, '/scripts']);
addpath([loc, '/solver']);
addpath([loc, '/utils']);
addpath('~/git/reconct/reconAlgos/')
addpath('~/git/reconct/ressources/')



xcat = load('./XCAT/XCAT_PETCT.mat') ;


mu_120 = xcat.mu_120 ;
pet = xcat.pet ;
slice = 13 ;
pix_size = 1 ;

pet2 = zeros(size(pet)) ;

pet2(pet==2) = 15 ; % soft tissues
pet2(pet==5) = 40 ; % ribs
pet2(pet==6) = 42 ; % vertebrae
pet2(pet==4) = 8 ; % lungs
pet2(pet==75) = 60 ; % heart
pet2(pet==50) = 55 ; % aort 1
pet2(pet==30) = 45 ; % aort 2


%% loading phantom data
x1_gt = mu_120(:,:,slice)';
x2_gt = pet2(:,:,slice)';
N = size(x1_gt,1) ;
param.dimImage = N ;
param.x1_gt = x1_gt ;
param.x2_gt = x2_gt ;

% figure(1)
% imagesc(x1_gt)  ; colormap gray ; axis image ; set(gca,'XTick',[],'YTick',[]) ;
% title('True attenuation image')
% pause(0.1)
% 
% figure(2)
% imagesc(x2_gt)  ; colormap hot ; axis image ; set(gca,'XTick',[],'YTick',[]) ;
% title('True radioactivity image')
% pause(0.1)

vol_geom = astra_create_vol_geom(N, N);
%% preparing CT scan

% realistic fan-beama
angles = 0:0.06:pi ;
det_width = 1.2/pix_size;
det_count = 750 ;
source_origin =  600/ pix_size;
origin_det = 600 / pix_size ;

proj_geom_pet = astra_create_proj_geom('fanflat', det_width, det_count, angles, source_origin, origin_det);
proj_id1 = astra_create_projector('line_fanflat', proj_geom_pet, vol_geom);


A = @(x) astra_create_sino2(x,proj_id1); 
AT = @(y) astra_create_backprojection2(y,proj_id1); 
param.A = A ;
param.AT = AT ;

%% preparing PET scan

% parralel beam
angles_pet = 0:0.03:pi ;
detector_width = 1 ;

proj_geom_pet = astra_create_proj_geom('parallel', detector_width, N,angles_pet);
proj_id2 = astra_create_projector('linear', proj_geom_pet, vol_geom);


FWHM = 5 ;
sigma_mm = FWHM/2.3555 ;
sigma_pet = sigma_mm/pix_size ;

nPSF = round(N/20) ;
if (mod(nPSF,2)==0)
    h = fspecial('gaussian',[nPSF-1 nPSF-1],sigma_pet) ;
else
    h = fspecial('gaussian',[nPSF nPSF],sigma_pet) ;
end



P = @(x) astra_create_sino2(conv2(x,h,'same'),proj_id2); 
PT = @(y) conv2(astra_create_backprojection2(y,proj_id2),h,'same') ; 
param.P = P ;
param.PT = PT ;



%% data aquisition
sinogram_ct = A(x1_gt);
param.I = 3e5 ; % intensity
param.bckg_ct = 0  ;


y1bar = param.I*exp(-sinogram_ct) + param.bckg_ct ;
y1 = poissrnd(y1bar) ;


param.tau = 1 ;
param.attn = ones(length(angles_pet),N) ;
param.bckg_pet = 0.0001  ;

y2bar = param.tau*param.attn.*P(x2_gt)  +  param.bckg_pet  ;
y2 = poissrnd(y2bar) ;


sinogram_pet = param.tau*P(x2_gt);

% preparing reco

% param.method = 'ADMM' ;
% param.prior='JTVl2' ;
% param.beta_prior = 0 ;

% param.gamma1 = 0.002 ;
% param.gamma2 = 100000 ;

% param.gamma1 = 1 ;
% param.gamma2 = 200000 ;  %pas mal, un pou lisse
% param.n_iter= 100 ;
% param.n_inner_iter_ct = 3 ;
% param.n_inner_iter_pet = 3 ;
% param.rho_init = 50 ;


param.method = 'QPLS' ;
param.beta_pls = 0.0001 ;

%param.beta_prior1 = 1000000 ;
%param.beta_prior2 = 500 ;
param.beta_prior1 = 0 ;
param.beta_prior2 = 0 ;




param.pls_method = '2var' ;
param.n_iter= 20 ;
param.n_inner_iter_ct = 30 ;
param.n_inner_iter_pet = 30 ;


% param.beta_prior1 = 0.00001 ;
% param.beta_prior2 = 0.00001 ;
% param.pls_method = '1var' ; 
% param.n_iter= 200 ;



[x1,x2] = reconPETCT(y1,y2,param) ;









function y=astra_create_sino2(x, proj_id)
    [~,y]=astra_create_sino(x,proj_id) ;
end
 

function y=astra_create_backprojection2(x, proj_id)
    [~,y]=astra_create_backprojection(x,proj_id) ;
end


