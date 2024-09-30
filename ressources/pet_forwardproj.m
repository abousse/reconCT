% Copyright University College London 2015,2016,2017
% Author: Alexandre Bousse, Institute of Nuclear Medicine, UCL, London, UK
% For internal research only.




function y = pet_forwardproj(x,param)
% General forward projector





N = size(x,1) ;
sigma_mm = param.FWHM/2.3555 ;
sigma_time_mm = param.FWHM_TOF/2.3555 ;


sigma_vox = sigma_mm/param.voxsize ;
sigma_time_vox = sigma_time_mm/param.voxsize ;
phi = 180*param.phi/pi ;
nPhi = length(phi) ; % now nPhi is the size of the subset....

nPSF = param.nPSF ;
nPSF_time = N ;

if (mod(nPSF,2)==0)
    h = fspecial('gaussian',[1 nPSF-1],sigma_vox) ;
else
    h = fspecial('gaussian',[1 nPSF],sigma_vox) ;
end

if (mod(nPSF_time,2)==0)
    h_time = fspecial('gaussian',[1 nPSF_time-1],sigma_time_vox) ;
else
    h_time = fspecial('gaussian',[1 nPSF_time],sigma_time_vox) ;
end



H = {h,h} ;
%H_time = {1,h_time} ;
H_time = {h_time,1} ;

if param.isTOF
    y = zeros(N,N,nPhi) ;
else
    y = zeros(N,nPhi) ;
end


if (param.useGPU == 1 && param.isTOF == 1)  % GPU in 2D only if TOF case
    x = gpuArray(single(x)) ;
    y = gpuArray(single(y)) ;
end

x = convnsep(H,x,'same') ;

for i = 1 : nPhi
    
    im_rot = imrotate(x,phi(i),'bilinear','crop') ;
    
    if param.isTOF
        y(:,:,i) = convnsep(H_time,im_rot,'same') ;
    else
        %sino(:,i) = (sum(im_rot,2)) ;
        y(:,i) = (sum(im_rot,1))' ;
        
    end
end

if (param.useGPU == 1 && param.isTOF == 1)
    y = double(gather(y)) ;
    %         else
    %             sino = sino ;
end








