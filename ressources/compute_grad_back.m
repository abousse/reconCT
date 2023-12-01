function x = compute_grad_back (y,varargin)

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



x = zeros(size(y,1),size(y,2)) ;






x = x + ( y(:,:,1) + factor*circshift(y(:,:,1),-[1,0]) ) ;
x = x + ( y(:,:,2) + factor*circshift(y(:,:,2),-[0,1]) ) ;
    

end