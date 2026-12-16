function [inBeam, dFace] = slab_in_beam_mask(geom, cfg)
% SLAB_IN_BEAM_MASK  Phan tu ban co trong tam nam TRONG be rong dam (|d| < b/2).
% Ban duoc chia luoi qua tim dam, nen cac phan tu sat tim dam thuc chat la
% than/canh dam: luc cat o do da duoc kiem tra trong tinh dam (D6b, 28/11).
% Kiem tra cat ban chi lay cac phan tu ngoai mep dam (dFace > 0).
%   inBeam(i) : true neu phan tu ban i nam trong be rong mot dam bat ky
%   dFace(i)  : khoang cach nho nhat tu trong tam den mep dam (m), am = trong dam
P = containers.Map(geom.pointName, num2cell(geom.XYZ, 2));
nA = numel(geom.area.name); cen = zeros(nA, 2);
for i = 1:nA
    X = cell2mat(cellfun(@(q) P(q), geom.area.pts{i}(:), 'uni', 0));
    cen(i,:) = mean(X(:,1:2), 1);
end
isBeam = ismember(geom.frame.sec, {cfg.sec.DN, cfg.sec.DD, cfg.sec.DCT});
A1 = geom.frame.xyz1(isBeam,1:2); A2 = geom.frame.xyz2(isBeam,1:2); sec = geom.frame.sec(isBeam);
hb = zeros(numel(sec),1);
hb(strcmp(sec, cfg.sec.DN))  = cfg.b.DN/2;
hb(strcmp(sec, cfg.sec.DD))  = cfg.b.DD/2;
hb(strcmp(sec, cfg.sec.DCT)) = cfg.b.DCT/2;
dA = A2 - A1; L2 = max(sum(dA.^2, 2), eps);
dFace = zeros(nA,1);
for i = 1:nA
    c = cen(i,:);
    t = max(0, min(1, sum((c - A1).*dA, 2) ./ L2));
    d = vecnorm(A1 + t.*dA - c, 2, 2);
    dFace(i) = min(d - hb);
end
inBeam = dFace < 0;
end
