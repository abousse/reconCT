function x = reconCT(y,param)


switch param.method
    case 'PWLS'
        x = reconCT_PWLS (y,param) ;
    case 'LBFGS'
        x = reconCT_LBFGS (y,param) ;
    case 'SPS'    
        x = reconCT_SPS (y,param) ;
    case 'CP1'
        x = reconCT_CP1(y,param) ;
    case 'CP2'
        x = reconCT_CP2(y,param) ;
    case 'ADMM'
        x = reconCT_ADMM(y,param) ;
end