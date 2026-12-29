function M1 = AverageSigma_MT(M1, strng)
% Compute average conductivity at nodes inside the whole of the domain. 

Mtemp=M1;
if strcmp(strng,'TE')
    ny1 = M1.ny+1;     nz1 = M1.nz+1;
    temp = 10.^(M1.reg);      % For TE working with conductivity, convert log to linear
elseif strcmp(strng,'TM')
    % replace all the existing values by removing the top nzAir-1 layers
    M1.c=M1.cn; M1.ch=M1.chn; M1.nz=M1.nzn; M1.reg=M1.regn;
    ny1 = M1.ny+1;     nz1 = M1.nz+1;
    temp = 10.^(-M1.reg);     % For TM convert log to linear resistivity
end

for iz = 1:nz1
    iz1 = max(1,iz-1);
    iz2 = min(M1.nz,iz);
    disp(iz1, iz2)
    wz1 = 0.0;
    if(iz > 1) wz1 = M1.c(iz-1)/2.0;           end
    wz2 = M1.c(M1.nz)/2.0;
    if (iz < nz1) wz2 = M1.c(iz)/2.0;          end
    
    for iy  =  1:ny1
        iy1 = max(1,iy-1);
        iy2 = min(M1.ny,iy);
        wy1 = M1.b(1)/2.0;
        if(iy > 1) wy1 = M1.b(iy-1)/2.0;            end
        wy2 = M1.b(M1.ny)/2.0;
        if(iy < ny1) wy2 = M1.b(iy)/2.0;            end
        
        % M1.sx
        s1 = temp(iy1,iz1);        s2 = temp(iy2,iz1);
        s3 = temp(iy1,iz2);        s4 = temp(iy2,iz2);
        
        M1.sx(iy,iz) = wy1*wz1*s1 + wy2*wz1*s2 + wy1*wz2*s3 + wy2*wz2*s4;
        M1.sx(iy,iz) = M1.sx(iy,iz)/(M1.bh(iy)*M1.ch(iz));
    end
end
temp=M1.sx;     M1=Mtemp;       M1.sx=temp;
end