function [psi0,psi1]= huber(x,delta)

psi0 = (x.^2/2).*(abs(x)<=delta) + (delta*abs(x) - delta^2 / 2  ).*(abs(x)>delta) ;
psi1 = x.*(abs(x)<=delta) + delta.*(x>delta) - delta.*(x<-delta) ;

end