function [M1DTE, M1DTML, M1DTMR] = matrix_1D(M1, imode)
M1DTE = []; M1DTML = []; M1DTMR = [];

if strcmp(imode,'TE')
    nz = M1.nz;   % total number of cells present in the model, nz+1 (number of grids)
    N = 3*(nz-1) + 2;
    p = zeros(N,1);  q = p;   r = p;  rhsvec = zeros(nz+1,1);
    
    s = 0;
    for iz = 1:nz+1
        if(iz == 1)              % Top surface, EF = 1.0;
            s = s+1;	p(s) = 1;	q(s) = 1;		r(s) = 1;
            rhsvec(iz) = 1.0;     % RHS, B.C.
        elseif(iz == nz+1)        % Bottom Boundary
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = 1;
        else                     % All other nodes
            Tz(1) = 1.0/M1.c(iz-1)/M1.ch(iz);
            Tz(3) = 1.0/M1.c(iz)/M1.ch(iz);
            Tz(2) = -(Tz(1)+Tz(3));
            s = s+1;	p(s) = iz;	q(s) = iz-1;	r(s) = Tz(1);
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = Tz(2);
            s = s+1;	p(s) = iz;	q(s) = iz+1;	r(s) = Tz(3);
        end
    end
    M1DTE = sparse(p(1:s), q(1:s), r(1:s), nz+1, nz+1);
end
end