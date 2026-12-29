function M2DTE = matrix_2D(M1, imode)
% form the secondary field matrices
M2DTE = []; 

if strcmp(imode,'TE')
    Ny = M1.ny+1;     Nz = M1.nz+1;
    N = 5*(Ny-2)*(Nz-2) + 2*Ny + 2*Nz - 4;
    p = zeros(N, 1);  q = p;  r = p;

    m = 0; s = 0;
    for iz = 1:Nz
        for iy = 1:Ny
            m = m+1;
            
            if(iy > 1 && iy < Ny) && (iz > 1 && iz < Nz)
                % All the internal nodes
                Ty(1) = 1.0/(M1.ch(iz)*M1.c(iz-1));
                Ty(2) = 1.0/(M1.bh(iy)*M1.b(iy-1));
                Ty(4) = 1.0/(M1.bh(iy)*M1.b(iy));
                Ty(5) = 1.0/(M1.ch(iz)*M1.c(iz));
                Ty(3) = -(Ty(1)+Ty(2)+Ty(4)+Ty(5));
%                 diag2DTE(m, 1) = M1.sx(iy,iz);
                
                s = s+1;       p(s) = m;     q(s) = m-Ny;    r(s) = Ty(1);
                s = s+1;       p(s) = m;     q(s) = m-1;     r(s) = Ty(2);
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = Ty(3);
                s = s+1;       p(s) = m;     q(s) = m+1;     r(s) = Ty(4);
                s = s+1;       p(s) = m;     q(s) = m+Ny;    r(s) = Ty(5);
            elseif(iz == 1 && iy > 1 && iy < Ny)
                % Top surface nodes, field is set as 1.0
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = 1;
            else
                % Left and right and bottom boundary nodes
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = 1;
            end
        end
    end
    M2DTE = sparse(p, q, r, Ny*Nz, Ny*Nz);
end
end