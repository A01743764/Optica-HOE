function varargout=hoe_final_geometria(accion,varargin)
% Geometria compartida por el calculo y la regeneracion.
switch accion
    case 'leer'
        [varargout{1:nargout}]=leerCAD(varargin{:});
    case 'ajustar'
        [varargout{1:nargout}]=ajusteCAD(varargin{:});
    case 'altura'
        varargout{1}=altura(varargin{:});
    case 'sistema'
        varargout{1}=sistema(varargin{:});
end
end

function [V,F,sha]=leerCAD(file)
assert(exist(file,'file')==2,'Falta el STL original (mm): %s',file);
tr=stlread(file);
V=tr.Points*1e-3; F=tr.ConnectivityList;
if nargout<3, return; end
fid=fopen(file,'rb');
assert(fid>=0,'No se pudo abrir el STL: %s',file);
cerrar=onCleanup(@() fclose(fid));
md=javaMethod('getInstance','java.security.MessageDigest','SHA-256');
while ~feof(fid)
    bytes=fread(fid,2^20,'*int8');
    if ~isempty(bytes), md.update(bytes); end
end
sha=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function h=altura(coeff,radius,x)
a=x(:).'/radius; b=a.';
% Omitir el piston: la altura relativa en el centro del HOE vale cero.
h=coeff(2)*a+coeff(3)*b+coeff(4)*a.^2+coeff(5)*b.*a+coeff(6)*b.^2;
end

function g=sistema(R,center,eyeDist,D,theta)
assert(norm(R*R'-eye(3),'fro')<1e-9 && abs(det(R)-1)<1e-9, ...
    'La base local del MAT debe ser ortonormal y de mano derecha.');
assert(all(isfinite(center)) && eyeDist>0 && D>0 && theta>0 && theta<pi/2, ...
    'La geometria requiere distancias positivas e incidencia entre 0 y 90 grados.');
g.ki=[sin(theta) 0 -cos(theta)]; g.ko=[0 0 1];
g.H=center; g.E=center+[0 0 eyeDist]*R; g.Q=center+[0 0 -D]*R;
g.S=center-0.5*g.ki*R;
n=R(3,:);
assert(dot(g.E-g.H,n)>0 && dot(g.S-g.H,n)>0 && dot(g.Q-g.H,n)<0, ...
    'Ojo y fuente deben quedar frente al HOE, y la imagen virtual detras.');
assert(abs(norm(g.E-g.H)-eyeDist)<1e-9 && abs(norm(g.Q-g.H)-D)<1e-9 && ...
    abs(norm(g.Q-g.E)-(D+eyeDist))<1e-9 && ...
    abs(dot((g.H-g.S)/norm(g.H-g.S),n)+cos(theta))<1e-9 && ...
    norm((g.E-g.H)/eyeDist-g.ko*R)<1e-9, 'Distancias o vectores inconsistentes.');
end

function [R,center,coeff,radius,fitRMS,qfit]=ajusteCAD(V,faces,W,normalFlip)
% Seleccionar y ajustar la misma cara de RFinal, cualquiera que sea el signo.
validateattributes(normalFlip,{'numeric'},{'scalar','real','finite'});
assert(abs(normalFlip)==1,'normalFlip debe ser +1 o -1.');
cent=(V(faces(:,1),:)+V(faces(:,2),:)+V(faces(:,3),:))/3;
targetCAD=(min(V)+max(V))/2;
[~,j]=min(sum((cent-targetCAD).^2,2)); center=cent(j,:);
n=cross(V(faces(j,2),:)-V(faces(j,1),:),V(faces(j,3),:)-V(faces(j,1),:));
assert(norm(n)>0,'Triangulo degenerado.'); n=n/norm(n);
ref=[0 0 1]; if abs(dot(ref,n))>0.95, ref=[0 1 0]; end
u=cross(ref,n); u=u/norm(u); v=cross(n,u); R=[u;v;n];
v=(V-center)*R';
p1=v(faces(:,1),:); p2=v(faces(:,2),:); p3=v(faces(:,3),:);
normals=cross(p2-p1,p3-p1,2);
normals=normals./max(sqrt(sum(normals.^2,2)),eps);
c=(p1+p2+p3)/3;
% Seleccionar caras de la misma orientacion y cercanas en altura.
% Evitar mezclar superficies opuestas del laminado.
good=normals(:,3)>0.8;
if nnz(good)<6, good=normals(:,3)<-0.8; end
fitOK=false;
for radius=[0.025 0.04 0.06 0.09]
    use=good & hypot(c(:,1),c(:,2))<=radius & abs(c(:,3))<0.004;
    ids=unique(faces(use,:)); q=v(ids,:);
    if size(q,1)<12, continue; end
    a=q(:,1)/radius; b=q(:,2)/radius;
    G=[ones(size(a)),a,b,a.^2,a.*b,b.^2];
    if rank(G)<6 || cond(G)>1e4, continue; end
    coeff=G\q(:,3);
    res=q(:,3)-G*coeff;
    % Descartar puntos alejados del ajuste (posibles otras capas).
    keep=abs(res-median(res))<=max(5e-5,3*median(abs(res-median(res))));
    if nnz(keep)<12 || rank(G(keep,:))<6, continue; end
    coeff=G(keep,:)\q(keep,3); qfit=q(keep,:);
    if any(min(qfit(:,1:2))> -W/2) || any(max(qfit(:,1:2))<W/2), continue; end
    fitRMS=sqrt(mean((G(keep,:)*coeff-qfit(:,3)).^2));
    fitOK=true; break
end
assert(fitOK,'Malla insuficiente para ajuste local. Exportar STL mas fino o revisar cara.');
% Girar 180 grados alrededor de y. El vidrio y los puntos de ajuste siguen
% en su sitio: h_nueva(x,y)=-h_anterior(-x,y) cuando se invierte el signo.
R=diag([normalFlip 1 normalFlip])*R;
qfit=qfit.*[normalFlip 1 normalFlip];
coeff=coeff.*[normalFlip;1;normalFlip;normalFlip;1;normalFlip];
end
