function [x1,x2] = reconPET_CTguided(x1,y2,param)

switch param.method

    case 'ADMM'
        [x1,x2] = reconPET_CTguided_ADMM(x1,y2,param) ;
end