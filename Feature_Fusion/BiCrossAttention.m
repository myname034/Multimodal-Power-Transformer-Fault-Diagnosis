function [F,H]=BiCrossAttention(A,V,P,nHeads)
if nargin<4,nHeads=2;end
F=multihead_attention(P.crossD2VQ*A,P.crossD2VK*V,P.crossD2VV*V,nHeads);
H=multihead_attention(P.crossV2DQ*V,P.crossV2DK*A,P.crossV2DV*A,nHeads);
end
