function out=ejemplo_reproducible(ejecutar)
% Ejemplo SINTETICO: no contiene geometria ni logotipo de Vitro.
% ejemplo_reproducible(false) genera entradas, sin resolver la optica.
% ejemplo_reproducible(true) ejecuta el mismo modelo de entrega.
% Requiere MATLAB R2018b+ con Java, igual que HOE_Final_R1.
if nargin<1, ejecutar=true; end
root=fileparts(mfilename('fullpath'));
folder=fullfile(root,'ejemplo_sintetico');
if ~exist(folder,'dir'), mkdir(folder); end
cadFile=fullfile(folder,'parabrisas_sintetico.stl');
logoFile=fullfile(folder,'objetivo_sintetico.png');
% Paraboloide de prueba de 240 x 160 mm, radio nominal 2000 mm.
% STL en mm; no representa el parabrisas real.
[x,y]=meshgrid(-120:5:120,-80:5:80);
z=(x.^2+y.^2)/(2*2000);
faces=delaunay(x(:),y(:));
V=[x(:),y(:),z(:)];
% Orientar triangulos hacia +z para una normal reproducible.
n=cross(V(faces(:,2),:)-V(faces(:,1),:),V(faces(:,3),:)-V(faces(:,1),:),2);
flip=n(:,3)<0; faces(flip,[2 3])=faces(flip,[3 2]);
stlwrite(triangulation(faces,V),cadFile);
% Objetivo binario sencillo: dos letras H, O, no logo corporativo.
im=zeros(100,260,'uint8');
im(20:80,25:38)=255; im(20:80,85:98)=255; im(44:56,25:98)=255;
im(20:80,145:220)=255; im(33:67,158:207)=0;
imwrite(im,logoFile);
fprintf('Entradas SINTETICAS generadas en %s\n',folder);
out='';
if ejecutar
    out=HOE_Final_R1(cadFile,logoFile,1,fullfile(folder,'resultados'),'SINTETICO: paraboloide y objetivo HO de prueba');
    fprintf('Resultado SINTETICO (no Vitro): %s\n',out);
end
end
