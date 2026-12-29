function xy = node_coords_km(y, z, CData)
% Physical node coordinates [y z] in km, used for nearest-neighbour
% searches in cell_birth and cell_death. y is stored in km; z is stored as
% log10(z in m) when CData.logdomain is true, otherwise in km. Distances
% then match the (m, m) metric of the forward mapping in Fwd_response.
if CData.logdomain
    z = 10.^z / CData.scale;
end
xy = [y(:) z(:)];
end
