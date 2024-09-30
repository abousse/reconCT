% Copyright University College London 2015,2016,2017
% Author: Alexandre Bousse, Institute of Nuclear Medicine, UCL, London, UK
% For internal research only.


function im = pet_backproj(sino,param)


if param.isTOF
    N = size(sino,2) ;
else
    N = size(sino,1) ;
end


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
im = zeros(N,N) ;

if (param.useGPU == 1 && param.isTOF == 1) % GPU in 2D only of TOF case
    im = gpuArray(single(im)) ;
    sino = gpuArray(single(sino)) ;
end

for i = 1 : nPhi
    
    if param.isTOF
        r_sino = convnsep(H_time,sino(:,:,i),'same') ;
    else
        r_sino = repmat( (sino(:,i))', [N, 1]   ) ;
    end
    
    im = im + imrotate(r_sino,-phi(i),'bilinear','crop') ;
    
end

im = convnsep(H,im,'same') ;

if (param.useGPU == 1)
    im = double(gather(im)) ;
else
    im = double(im) ;
end






    