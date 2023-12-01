function [Dx] = compute_grad (x,varargin)

if isempty(varargin)
   sgn = '-' ;
else
   sgn = varargin{1} ;
end

switch sgn
    case '-'
        factor = - 1;
    case '+'
        factor = 1 ;
end


Dx = zeros([size(x),2]) ;

Dx(:,:,1) = (x + factor*circshift(x,[1,0])) ;
Dx(:,:,2) = (x + factor*circshift(x,[0,1])) ;
