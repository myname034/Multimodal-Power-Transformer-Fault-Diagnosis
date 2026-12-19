function P=image_patches(filename,sz,ps)
if nargin<2, sz=64; end
if nargin<3, ps=16; end
assert(mod(sz,ps)==0);
if ischar(filename)||isstring(filename), a=imread(filename); else, a=filename; end
if ndims(a)==2, a=repmat(a,1,1,3);end
if size(a,3)==4, a=a(:,:,1:3); end
assert(size(a,3)==3);
a=im2single(imresize(a,[sz sz]));
n=sz/ps;P=zeros(3*ps*ps,n*n,'single');j=0;
for r=1:n
 for c=1:n
 j=j+1; q=a((r-1)*ps+(1:ps),(c-1)*ps+(1:ps),:);
 P(:,j)=q(:);
 end
end
end
