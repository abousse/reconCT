function [x1,x2,scores] = reconPETCT(y1,y2,param)


switch param.method

    case 'ADMM'
        [x1,x2] = reconPETCT_ADMM(y1,y2,param) ;
    case 'QPLS'
        [x1,x2,scores] = reconPETCT_QPLS(y1,y2,param) ;
        
        
end