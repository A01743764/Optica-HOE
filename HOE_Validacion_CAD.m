function HOE_Validacion_CAD(cadFile,Pinterior)
% Auditoria geometrica independiente del HOE. MATLAB local (R2020b+).
% HOE_Validacion_CAD; HOE_Validacion_CAD('parabrisas.stl', [x y z]);
% STL en mm; Pinterior en m (opcional). No modifica ningun archivo optico.
% Sin Pinterior se usa la inversion de HOE_Final_Geometria, NO una prueba
% de que el lado elegido sea realmente el habitaculo.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(cadFile), cadFile=fullfile(root,'parabrisas.stl'); end
if nargin<2, Pinterior=[]; end
if ~isempty(Pinterior)
    validateattributes(Pinterior,{'numeric'},{'real','finite','numel',3});
    Pinterior=reshape(Pinterior,1,3);
end
assert(isfile(cadFile),'No se encontro el STL: %s',cadFile);
out=fullfile(root,'resultados_Validacion_CAD'); if ~isfolder(out), mkdir(out); end
W=.020; lambda=532e-9; theta=30*pi/180; K=2*pi/lambda*(1+cos(theta));
radii=[.025 .04 .06 .09]; orders=2:4;
tr=stlread(cadFile); V0=tr.Points*1e-3; F0=tr.ConnectivityList;
assert(all(isfinite(V0(:))),'STL con coordenadas no finitas.');
% Soldar solo vertices exactamente coincidentes. No suavizar ni subdividir.
[V,~,iv]=unique(V0,'rows'); F=reshape(iv(F0),size(F0));
C=(V(F(:,1),:)+V(F(:,2),:)+V(F(:,3),:))/3;
raw=cross(V(F(:,2),:)-V(F(:,1),:),V(F(:,3),:)-V(F(:,1),:),2);
area2=sqrt(sum(raw.^2,2)); valid=area2>0; raw=raw./max(area2,eps);
[~,j0]=min(sum((C-(min(V)+max(V))/2).^2,2)+~valid*1e100);
assert(valid(j0),'No hay triangulos validos.'); origin=C(j0,:); n=raw(j0,:);
if isempty(Pinterior)
    n=-n; warning('Normal invertida como en Geometria. Confirmar lado interior visualmente.');
else
    assert(abs(dot(n,Pinterior-origin))>1e-9,'Pinterior no distingue el lado.');
    if dot(n,Pinterior-origin)<0, n=-n; end
end
% Reproducir la seleccion de cara de HOE_Final_Geometria, y registrar TODAS
% las intersecciones locales para detectar paredes/capas ambiguas.
ids=find(valid & abs(raw*n.')>.8); hits=zeros(0,2);
for f=ids.'
    a=V(F(f,1),:); e1=V(F(f,2),:)-a; e2=V(F(f,3),:)-a;
    M=[n.' -e1.' -e2.'];
    if rcond(M)<1e-12, continue; end
    t=M\(a-origin).';
    if abs(t(1))<.09 && t(2)>=-1e-9 && t(3)>=-1e-9 && t(2)+t(3)<=1+1e-9
        hits(end+1,:)=[t(1),f]; %#ok<AGROW>
    end
end
assert(~isempty(hits),'Sin intersecciones locales.');
[bestT,ih]=max(hits(:,1)); j=hits(ih,2);
center=origin+bestT*n; inward=n; hits=sortrows(hits,1);
n=raw(j,:); if dot(n,inward)<0, n=-n; end
ref=[0 0 1]; if abs(dot(ref,n))>.95, ref=[0 1 0]; end
u=cross(ref,n); u=u/norm(u); v=cross(n,u); R=[u;v;n];
Q=(V-center)*R'; c=(C-center)*R';
if ~isempty(Pinterior), assert(dot(n,Pinterior-center)>0,'Revisar Pinterior.'); end
fprintf('CAD: %d vertices originales, %d unicos, %d caras (%d degeneradas)\n',size(V0,1),size(V,1),size(F,1),nnz(~valid));
fprintf('Dimensiones STL (mm): %.3f %.3f %.3f\n',1000*(max(V)-min(V)));
fprintf('Cara inicial %d; cara seleccionada %d; centro [%.6f %.6f %.6f] m\n',j0,j,center);
fprintf('Normal local: [%.6f %.6f %.6f]\n',n);
levels=unique(round(hits(:,1)*1e6)/1e6); fprintf('Intersecciones normales distintas (mm):'); fprintf(' %.4f',levels*1e3); fprintf('\n');
writetable(array2table([hits(:,2),hits(:,1)*1e3],'VariableNames',{'Face','NormalOffset_mm'}),fullfile(out,'intersecciones.csv'));
% Conectividad por aristas en una zona local. Se excluyen aristas no
% manifold y caras muy inclinadas. No se exige winding coherente.
% Caja de vertices de cara para no perder triangulos que cruzan el HOE.
lo=min(min(Q(F(:,1),:),Q(F(:,2),:)),Q(F(:,3),:));
hi=max(max(Q(F(:,1),:),Q(F(:,2),:)),Q(F(:,3),:));
local=valid & abs(raw*n.')>.8 & all(lo(:,1:2)<=.09 & hi(:,1:2)>=-.09,2) & lo(:,3)<=.015 & hi(:,3)>=-.015;
local(j)=true; lf=find(local); f=F(lf,:); m=size(f,1);
edges=sort([f(:,[1 2]);f(:,[2 3]);f(:,[3 1])],2); owner=repmat((1:m)',3,1);
[~,~,ei]=unique(edges,'rows'); [es,ix]=sort(ei); ow=owner(ix);
starts=[1;find(diff(es))+1]; ends=[starts(2:end)-1;numel(es)];
pair=starts(ends-starts==1); a=ow(pair); b=ow(pair+1);
% Solo unir caras con normales aproximadamente paralelas (sin signo).
keep=abs(sum(raw(lf(a),:).*raw(lf(b),:),2))>.8;
g=graph(a(keep),b(keep),[],m); comp=conncomp(g); seed=find(lf==j,1);
selected=false(size(F,1),1); selected(lf(comp==comp(seed)))=true;
fprintf('Caras locales: %d; componente por aristas de la cara elegida: %d\n',m,nnz(selected));
if nnz(selected)<3, warning('Componente pequena: posibles discontinuidades o STL sin soldar.'); end
% Comparar dos familias: filtro anterior y componente conectada. El
% segundo no garantiza una superficie unica: inspeccionar secciones.
rows=cell(0,17); fits=struct('method',{},'rad',{},'order',{},'q',{},'coef',{},'powers',{},'res',{},'cv',{},'coverage',{},'pred',{},'phase',{});
legacy=struct('found',false); good=valid & (raw*raw(j,:).'>.8);
[xg,yg]=meshgrid(linspace(-W/2,W/2,101)); corners=W/2*[-1 -1;-1 1;1 -1;1 1];
for r=radii
    use=good & hypot(c(:,1),c(:,2))<=r & abs(c(:,3))<.004;
    q=Q(unique(F(use,:)),:);
    % Reproducir exactamente el descarte del ajuste anterior (orden 2).
    if size(q,1)>=12
        [G,pw]=design(q(:,1)/r,q(:,2)/r,2);
        if rank(G)==6 && cond(G)<=1e4
            res=q(:,3)-G*(G\q(:,3)); ok=abs(res-median(res))<=max(5e-5,3*median(abs(res-median(res))));
            if ~legacy.found && nnz(ok)>=12 && rank(G(ok,:))==6 && all(min(q(ok,1:2))<=-W/2) && all(max(q(ok,1:2))>=W/2)
                legacy=struct('found',true,'radius',r,'q',q(ok,:),'coef',G(ok,:)\q(ok,3),'powers',pw);
                legacy.rms=sqrt(mean((G(ok,:)*legacy.coef-q(ok,3)).^2));
                fprintf('Ajuste Geometria reproducido: %d puntos, radio %.0f mm, RMS %.2f um\n',nnz(ok),r*1e3,legacy.rms*1e6);
            end
        end
    end
    % Usar vertices de componente conectada dentro del radio, sin descarte
    % estadistico de residuos: no esconder puntos desfavorables.
    qc=Q(unique(F(selected,:)),:); qc=qc(hypot(qc(:,1),qc(:,2))<=r,:);
    for method=1:2
        if method==1, pts=q; label='filtro_anterior'; else, pts=qc; label='conectado'; end
        for ord=orders
            [G,pw]=design(pts(:,1)/r,pts(:,2)/r,ord); np=size(G,2); nv=size(G,1);
            rmsv=NaN; cv=NaN; cn=Inf; coverage=false; R1=NaN; R2=NaN; phase=NaN; phaseStep=NaN; edgeMed=NaN; density=NaN; leverage=NaN; status='insuficiente';
            if nv>=np+2 && rank(G)==np
                cn=cond(G);
                if cn<=1e4
                    coef=G\pts(:,3); res=pts(:,3)-G*coef; rmsv=sqrt(mean(res.^2));
                    [U,~]=qr(G,0); lev=sum(U.^2,2); leverage=max(lev);
                    if all(lev<1-1e-8), cv=sqrt(mean((res./(1-lev)).^2)); end
                    kh=convhull(pts(:,1),pts(:,2)); coverage=all(inpolygon(corners(:,1),corners(:,2),pts(kh,1),pts(kh,2)));
                    density=nv/(polyarea(pts(kh,1),pts(kh,2))*1e6);
                    [R1,R2]=curvatures(coef,pw,r);
                    Gg=design(xg(:)/r,yg(:)/r,ord); pred=reshape(Gg*coef,size(xg));
                    % RMS de fase superficial nominal sin piston, NO error real.
                    phase=K*std(pred(:),1); dx=W/2048;
                    [gx,gy]=gradient(pred,W/100); phaseStep=K*dx*max([abs(gx(:));abs(gy(:))]);
                    status='diagnostico';
                    if coverage && nv>=2*np && isfinite(cv) && leverage<.95, status='candidato'; end
                    fits(end+1)=struct('method',label,'rad',r,'order',ord,'q',pts,'coef',coef,'powers',pw,'res',res,'cv',cv,'coverage',coverage,'pred',pred,'phase',phase); %#ok<AGROW>
                else, status='mal_condicionado'; end
            end
            if method==1, ff=F(use,:); else, ff=F(selected & hypot(c(:,1),c(:,2))<=r,:); end
            if ~isempty(ff)
                ee=unique(sort([ff(:,[1 2]);ff(:,[2 3]);ff(:,[3 1])],2),'rows'); edgeMed=median(vecnorm(V(ee(:,1),:)-V(ee(:,2),:),2,2))*1e3;
            end
            rows(end+1,:)={label,r*1e3,ord,nv,np,cn,rmsv*1e6,cv*1e6,coverage,R1,R2,phase,phaseStep,edgeMed,density,leverage,status}; %#ok<AGROW>
        end
    end
end
T=cell2table(rows,'VariableNames',{'Metodo','Radio_mm','Orden','Vertices','Coeficientes','Condicion','RMS_um','LOOCV_um','CubreHOE','R1_m','R2_m','FaseNominalRMS_rad','PasoFaseEstimado_rad','AristaMediana_mm','Densidad_mm2','MaxLeverage','Estado'});
writetable(T,fullfile(out,'metricas_CAD.csv')); disp(T);
% Seleccionar candidato conectado cuadratico por menor error de validacion
% cruzada, no por RMS de entrenamiento. Ordenes superiores son diagnosticos.
idx=find(strcmp(T.Metodo,'conectado') & T.Orden==2 & strcmp(T.Estado,'candidato'));
best=[]; bestIndex=[];
if ~isempty(idx)
    [~,ii]=min(T.LOOCV_um(idx)); bestIndex=idx(ii); rr=T.Radio_mm(bestIndex)/1000;
    best=fits(find(strcmp({fits.method},'conectado') & [fits.order]==2 & abs([fits.rad]-rr)<1e-10,1));
    fprintf('Candidato conectado cuadratico: radio %.0f mm, RMS %.3f um, LOOCV %.3f um\n',T.Radio_mm(bestIndex),T.RMS_um(bestIndex),T.LOOCV_um(bestIndex));
else
    warning('No hay ajuste conectado cuadratico con cobertura y redundancia suficientes. No recomendar compensacion CAD.');
end
% Comparar estabilidad de prediccion en el MISMO cuadrado HOE, sin piston.
% Las diferencias no son una incertidumbre metrologica ni mediciones.
comparison=cell(0,7);
for ii=1:numel(fits)
    for jj=ii+1:numel(fits)
        a=fits(ii); b=fits(jj); if ~a.coverage || ~b.coverage, continue; end
        dh=a.pred-b.pred; dh=dh-mean(dh(:));
        comparison(end+1,:)={a.method,a.rad*1e3,a.order,b.method,b.rad*1e3,b.order,sqrt(mean(dh(:).^2))*1e6}; %#ok<AGROW>
    end
end
TC=cell2table(comparison,'VariableNames',{'MetodoA','RadioA_mm','OrdenA','MetodoB','RadioB_mm','OrdenB','DiferenciaRMS_um'});
if isempty(comparison)
    TC=table(cell(0,1),zeros(0,1),zeros(0,1),cell(0,1),zeros(0,1),zeros(0,1),zeros(0,1),'VariableNames',{'MetodoA','RadioA_mm','OrdenA','MetodoB','RadioB_mm','OrdenB','DiferenciaRMS_um'});
end
TC.DiferenciaFaseRMS_rad=TC.DiferenciaRMS_um*1e-6*K;
writetable(TC,fullfile(out,'estabilidad_HOE.csv'));
save(fullfile(out,'validacion_CAD.mat'),'T','TC','fits','legacy','best','bestIndex','R','center','j','j0','hits','levels','Pinterior','W','lambda','theta','K','xg','yg','selected','local','cadFile');
% Figuras diagnosticas; los datos ya estan guardados.
fig=figure('Color','w','Name','CAD: orientacion');
subplot(1,2,1); hold on; axis equal; grid on;
patch('Faces',F,'Vertices',V,'FaceColor',[.8 .86 .9],'EdgeColor','none','FaceAlpha',.35);
plot3(center(1),center(2),center(3),'ro','MarkerFaceColor','r');
E=center+.6*n; S=center+[-.5*sin(theta) 0 .5*cos(theta)]*R; I=center-1.4*n;
plot3([E(1) center(1) I(1)],[E(2) center(2) I(2)],[E(3) center(3) I(3)],'b--');
plot3([S(1) center(1)],[S(2) center(2)],[S(3) center(3)],'Color',[.8 .4 .1]);
text(E(1),E(2),E(3),' Ojo'); text(I(1),I(2),I(3),' Imagen virtual'); text(S(1),S(2),S(3),' Fuente');
if ~isempty(Pinterior), plot3(Pinterior(1),Pinterior(2),Pinterior(3),'g*'); end
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)'); view(3); title('Orientacion: verificar habitaculo');
subplot(1,2,2); hold on; grid on; axis equal;
patch('Faces',F(local,:),'Vertices',Q*1e3,'FaceColor',[.8 .8 .8],'EdgeColor',[.6 .6 .6],'FaceAlpha',.25);
patch('Faces',F(selected,:),'Vertices',Q*1e3,'FaceColor',[.15 .65 .4],'EdgeColor',[.1 .4 .2],'FaceAlpha',.5);
plot3(0,0,0,'ro','MarkerFaceColor','r'); quiver3(0,0,0,0,0,20,0,'b','LineWidth',2);
xlim([-95 95]); ylim([-95 95]); zlim([-15 15]); xlabel('x (mm)'); ylabel('y (mm)'); zlabel('h (mm)'); view(3); title('Verde: componente conectada');
saveas(fig,fullfile(out,'A_orientacion.png'));
fig=figure('Color','w','Name','CAD: secciones y capas');
for ax=1:2
    subplot(1,2,ax); hold on; grid on;
    % Intersecciones exactas de triangulos con plano local y=0 o x=0.
    sectionPlot(Q,F(local,:),ax,[.65 .65 .65]); sectionPlot(Q,F(selected,:),ax,[.1 .55 .3]);
    plot(0,0,'ro'); xline(-10,':'); xline(10,':'); xlim([-90 90]); ylim([-15 15]);
    if ax==1, xlabel('x (mm), y=0'); else, xlabel('y (mm), x=0'); end
    ylabel('h (mm)'); title('Gris: local; verde: conectado');
end
saveas(fig,fullfile(out,'B_secciones.png'));
fig=figure('Color','w','Name','CAD: convergencia');
for p=1:2
    subplot(1,2,p); hold on; grid on;
    for mm=1:2
        if mm==1, lab='filtro_anterior'; else, lab='conectado'; end
        for ord=orders
            ix=strcmp(T.Metodo,lab)&T.Orden==ord;
            if p==1, val=T.RMS_um(ix); else, val=T.LOOCV_um(ix); end
            semilogy(T.Radio_mm(ix),max(val,eps),'-o','DisplayName',sprintf('%s O%d',lab,ord));
        end
    end
    set(gca,'YScale','log'); xlabel('Radio de ajuste (mm)'); ylabel('Error (um)'); legend('Location','best','Interpreter','none');
    if p==1, title('RMS de entrenamiento'); else, title('Validacion cruzada LOOCV'); end
end
saveas(fig,fullfile(out,'C_convergencia.png'));
if ~isempty(best)
    fig=figure('Color','w','Name','CAD: ajuste candidato');
    subplot(1,3,1); hold on; surf(xg*1e3,yg*1e3,best.pred*1e6,'EdgeColor','none','FaceAlpha',.7);
    scatter3(best.q(:,1)*1e3,best.q(:,2)*1e3,best.q(:,3)*1e6,20,'k','filled'); xlabel('x (mm)'); ylabel('y (mm)'); zlabel('h (um)'); view(3); grid on; title('Ajuste y vertices');
    subplot(1,3,2); scatter(best.q(:,1)*1e3,best.q(:,2)*1e3,35,best.res*1e6,'filled'); hold on; rectangle('Position',[-10 -10 20 20]); axis equal; grid on; colorbar; xlabel('x (mm)'); ylabel('y (mm)'); title('Residuos (um)');
    subplot(1,3,3); imagesc(xg(1,:)*1e3,yg(:,1)*1e3,-K*(best.pred-mean(best.pred(:)))); axis image xy; colorbar; xlabel('x (mm)'); ylabel('y (mm)'); title('Fase nominal sin piston (rad)');
    saveas(fig,fullfile(out,'D_ajuste_candidato.png'));
end
if legacy.found
    fig=figure('Color','w','Name','CAD: ajuste anterior');
    G=design(legacy.q(:,1)/legacy.radius,legacy.q(:,2)/legacy.radius,2); res=legacy.q(:,3)-G*legacy.coef;
    subplot(1,2,1); scatter3(legacy.q(:,1)*1e3,legacy.q(:,2)*1e3,legacy.q(:,3)*1e3,40,res*1e6,'filled'); colorbar; grid on; xlabel('x (mm)'); ylabel('y (mm)'); zlabel('h (mm)'); title('Vertices usados; color: residuo (um)');
    subplot(1,2,2); scatter(legacy.q(:,1)*1e3,legacy.q(:,2)*1e3,40,res*1e6,'filled'); hold on; rectangle('Position',[-10 -10 20 20]); axis equal; colorbar; grid on; xlabel('x (mm)'); ylabel('y (mm)'); title('Residuos anteriores (um)');
    saveas(fig,fullfile(out,'E_ajuste_anterior.png'));
end
fprintf('Resultados: %s\n',out);
fprintf('Candidato significa aptitud geometrica preliminar, NO precision optica ni validacion experimental.\n');
fprintf('Referencia: pi rad equivale a %.3f um de error de altura en pantalla de fase ideal.\n',pi/K*1e6);
end

function [G,pw]=design(x,y,ord)
% Orden de grado 2 igual al original: 1,x,y,x^2,xy,y^2.
pw=zeros((ord+1)*(ord+2)/2,2); k=0;
for d=0:ord
    for a=d:-1:0, k=k+1; pw(k,:)=[a,d-a]; end
end
G=zeros(numel(x),size(pw,1));
for k=1:size(pw,1), G(:,k)=x(:).^pw(k,1).*y(:).^pw(k,2); end
end

function [R1,R2]=curvatures(b,pw,r)
% Curvaturas principales exactas de la grafica h(x,y) en el origen,
% con signo de la normal hacia +z. Primera y segunda formas fundamentales.
get=@(a,c) b(find(pw(:,1)==a & pw(:,2)==c,1));
hx=get(1,0)/r; hy=get(0,1)/r;
H=[2*get(2,0),get(1,1);get(1,1),2*get(0,2)]/r^2;
I=eye(2)+[hx;hy]*[hx hy]; II=H/sqrt(1+hx^2+hy^2);
k=sort(real(eig(II,I))); R1=1/k(1); R2=1/k(2);
end

function sectionPlot(Q,F,ax,color)
% Cortar triangulos sin interpolar una superficie suave. ax=1: y=0.
other=3-ax; tol=1e-10;
for i=1:size(F,1)
    p=Q(F(i,:),:); s=p(:,other); if min(s)>tol || max(s)<-tol, continue; end
    pts=zeros(0,3);
    for e=1:3
        a=e; b=mod(e,3)+1;
        if abs(s(a))<=tol, pts(end+1,:)=p(a,:); end %#ok<AGROW>
        if s(a)*s(b)<0, pts(end+1,:)=p(a,:)+(p(b,:)-p(a,:))*(-s(a)/(s(b)-s(a))); end %#ok<AGROW>
    end
    if size(pts,1)>=2
        if size(pts,1)==3, pts=[pts;pts(1,:)]; end
        plot(pts(:,ax)*1e3,pts(:,3)*1e3,'Color',color,'LineWidth',1.2);
    end
end
end
