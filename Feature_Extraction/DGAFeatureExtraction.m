function F_DGA = DGAFeatureExtraction(C,P)

assert(ismatrix(C),'DGA input must be a 2-D matrix [M x Nd].');
[M,Nd] = size(C);
assert(M==5,'Expected five DGA gases; received %d.',M);
assert(Nd>=1,'DGA sequence is empty.');
widths = [3 5 7];
J = M*numel(widths)*2;
uRows = cell(J,1);
q = 0;

for g = 1:M
    for kw = widths
        h = (kw-1)/2;
        W = P.(sprintf('dgaSymW%d',kw));
        b = P.(sprintf('dgaSymB%d',kw));
        local = (g-1)*2 + (1:2);
        for f = 1:2
            q = q+1;
            x = C(g,:);
            response = W(local(f),1).*x;
            for j = 1:h
                idxPlus  = max(1,min(Nd,(1:Nd)+j));
                idxMinus = max(1,min(Nd,(1:Nd)-j));
                response = response + W(local(f),j+1).* ...
                    (x(idxPlus)+x(idxMinus));
            end
            uRows{q} = tanh(response + b(local(f)));
        end
    end
end

U = cat(1,uRows{:});
vRows = cell(J,1);
for q = 1:J
    u = U(q,:);
    idxMinus = max(1,(1:Nd)-1);
    idxPlus  = min(Nd,(1:Nd)+1);
    v = P.dgaTempW(q,1).*u(idxMinus) + ...
        P.dgaTempW(q,2).*u + ...
        P.dgaTempW(q,3).*u(idxPlus) + P.dgaTempB(q);
    vRows{q} = v;
end
V = cat(1,vRows{:});
F_DGA = tanh(P.dgaProjW*V + P.dgaProjB);
end
