function [x,omega] = diff_back2D (y,varargin)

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



im = zeros(size(y,1),size(y,2)) ;

omega = zeros(size(vect,1),1) ;

for i = 1 : size(vect,1)
    
    shift_vect = vect(i,:) ;
    im_shifted =   circshift(y(:,:,i),-shift_vect) ;
    omega(i) = 1/norm(shift_vect) ;
    switch weight
        case 'standard' 
            im = im + omega(i)*( y(:,:,i) + factor*im_shifted );
        case 'sqrt'
            im = im + sqrt(omega(i))*( y(:,:,i) + factor*im_shifted ) ;
        case 'ones'
            im = im + ( y(:,:,i) + factor*im_shifted ) ;
    end

    
    
    
end

x = im ;