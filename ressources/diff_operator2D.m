function [Dx,omega] = diff_operator2D (x,varargin)


if isempty(varargin)
    weight = 'standard' ;
    sgn = '-' ;
elseif length(varargin)<2
    weight = varargin{1} ;
    sgn = '-' ;
else
    weight = varargin{1} ;
    sgn = varargin{2} ;
end


Dx = zeros([size(x),8]) ;


list = [0 1 -1] ;

vect = zeros(9,2) ;
ii = 0 ;

for i = 1 : 3
    for j = 1 : 3
        ii = ii + 1 ;
        vect(ii,:) = [list(i) list(j)] ;
    end
end



vect(1,:) = [] ;

switch sgn
    case '-'
        factor = - 1;
    case '+'
        factor = 1 ;
end


omega = zeros(size(vect,1),1) ;
for i = 1 : size(vect,1)
    
    shift_vect = vect(i,:) ;
    
    omega(i) = 1/norm(shift_vect) ;
    switch weight
        case 'standard' 
            Dx(:,:,i) = omega(i)*(x + factor*circshift(x,shift_vect)) ;
        case 'sqrt'
            Dx(:,:,i) = sqrt(omega(i))*(x + factor*circshift(x,shift_vect)) ;
        case 'ones'
            Dx(:,:,i) = (x + factor*circshift(x,shift_vect)) ;
    end
    
    
end