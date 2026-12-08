function HOE_Convergencia(logoFile,modo)
% Convergencia del HOE PLANO. MATLAB local R2020b+, sin toolboxes especiales.
% HOE_Convergencia                  % estudio completo
% HOE_Convergencia('logo.png','rapido') % referencia y 40/80/120 iteraciones
% HOE_Convergencia('logo.png','malla')  % referencia y mallas 2560/3072
% HOE_Convergencia('logo.png','semillas') % 5 semillas a N=2048
% No usa CAD ni modifica otros archivos. Se guarda cada corrida al terminar.
% Los umbrales son propuestos, no especificaciones de Vitro.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(logoFile), logoFile=fullfile(root,'logo.png'); end
if nargin<2 || isempty(modo), modo='completo'; end
modo=validatestring(modo,{'completo','rapido','malla','semillas'});
assert(isfile(logoFile),'Falta el logo original: %s',logoFile);
out=fullfile(root,['resultados_Convergencia_' modo]); if ~isfolder(out), mkdir(out); end
[im,map,alpha]=imread(logoFile);
if ~isempty(map), im=reshape(map(double(im)+1,:),[size(im,1),size(im,2),3]); end
if isinteger(im), im=double(im)/double(intmax(class(im))); else, im=double(im); end
if size(im,3)>1, im=mean(im(:,:,1:3),3); end
if ~isempty(alpha), im=im.*(double(alpha)/max(1,max(double(alpha(:))))); end
assert(max(im(:))>0,'Logo vacio.');
mask=im>0.05*max(im(:)); im=im(any(mask,2),any(mask,1));
assert(all(size(im)>=2),'Logo demasiado pequeno.');
% Mismo campo inicial fisico para comparar mallas: interpolacion nearest
% de la fase aleatoria de referencia, sin generar ruido independiente.
% Esta eleccion no es una prueba de convergencia de una mascara fija.
rng(7); phaseRef=2*pi*rand(2048);
% columnas: N, semilla, iteraciones GS (diagnostico), iteraciones R1
long=any(strcmp(modo,{'completo','rapido'})); nIt=40+80*long;
plan=[2048 7 nIt nIt];
if any(strcmp(modo,{'completo','malla'})), plan=[plan;2560 7 40 40;3072 7 40 40]; end
if any(strcmp(modo,{'completo','semillas'})), plan=[plan;2048 1 40 40;2048 2 40 40;2048 3 40 40;2048 4 40 40]; end
allRows=table(); gsRows=table(); histories=cell(size(plan,1),1);
for r=1:size(plan,1)
    N=plan(r,1); seed=plan(r,2);
    fprintf('\nCorrida %d/%d: N=%d, semilla=%d, GS=%d, R1=%d\n',r,size(plan,1),plan(r,:));
    [rows,gs,hist]=runCase(im,N,seed,plan(r,3),plan(r,4),phaseRef);
    if isempty(allRows), allRows=rows; gsRows=gs; else, allRows=[allRows;rows]; gsRows=[gsRows;gs]; end %#ok<AGROW>
    histories{r}=hist;
    writetable(allRows,fullfile(out,'metricas.csv')); writetable(gsRows,fullfile(out,'convergencia_GS.csv'));
    save(fullfile(out,sprintf('N%d_seed%d.mat',N,seed)),'rows','gs','hist');
    save(fullfile(out,'progreso.mat'),'allRows','gsRows','histories','plan');
end
% Referencia 40/40; R1 siempre parte de GS40, incluso para 80 y 120.
base=allRows(allRows.N==2048 & allRows.Seed==7 & allRows.IterR1==40,:);
assert(height(base)==1,'Referencia 40/40 ausente.');
fprintf('\nReferencia 40/40: captura %.4f %% / %.4f %%; similitud %.4f / %.4f\n',base.CaptureR0_pct,base.Capture_pct,base.ScoreR0,base.Score);
fprintf('Diferencias respecto a ejecucion reportada (logo debe ser identico): %.5f pp, %.6f similitud\n',base.Capture_pct-37.6784,base.Score-.9008);
if abs(base.Capture_pct-37.6784)>.02 || abs(base.Score-.9008)>.0005, warning('Referencia no coincide: revisar logo y cambios antes de interpretar.'); end
% Comparaciones a presupuesto identico. Umbrales absolutos, propuestos.
mesh=sortrows(allRows(allRows.Seed==7 & allRows.IterR1==40,:),'N');
mesh.DeltaCapture_pp=abs(mesh.Capture_pct-base.Capture_pct);
mesh.DeltaScore=abs(mesh.Score-base.Score);
mesh.DeltaObjective_rel=abs(mesh.Objective-base.Objective)/max(abs(base.Objective),eps);
mesh.DeltaDepth_m=abs(mesh.Depth_m-base.Depth_m);
mesh.DeltaCommonScore=abs(mesh.CommonScore-base.CommonScore);
mesh.PasaPropuesto=mesh.DeltaCapture_pp<=1 & mesh.DeltaScore<=.01 & mesh.DeltaObjective_rel<=.03 & mesh.DeltaDepth_m<=.05+1e-12 & mesh.DeltaCommonScore<=.01;
writetable(mesh,fullfile(out,'comparacion_mallas.csv'));
% Comparacion entre las dos mallas mas finas, si existen.
if height(mesh)>1
    a=mesh(end-1,:); b=mesh(end,:);
    fprintf('Ultimas mallas: delta captura %.4f pp, delta similitud %.5f, delta objetivo relativo %.4g\n',abs(b.Capture_pct-a.Capture_pct),abs(b.Score-a.Score),abs(b.Objective-a.Objective)/max(abs(a.Objective),eps));
end
it=sortrows(allRows(allRows.N==2048 & allRows.Seed==7,:),'IterR1');
it.GainObjective_rel=(it.Objective-base.Objective)/max(abs(base.Objective),eps);
it.GainCapture_pp=it.Capture_pct-base.Capture_pct; it.GainScore=it.Score-base.Score;
writetable(it,fullfile(out,'comparacion_iteraciones.csv'));
if height(it)>1
    a=it(end-1,:); b=it(end,:);
    fprintf('Ultimos checkpoints R1: delta objetivo relativo %.4g, captura %.4f pp, similitud %.5f\n',abs(b.Objective-a.Objective)/max(abs(a.Objective),eps),abs(b.Capture_pct-a.Capture_pct),abs(b.Score-a.Score));
end
seeds=sortrows(allRows(allRows.N==2048 & allRows.IterR1==40,:),'Seed');
vars={'CaptureR0_pct','Capture_pct','ScoreR0','Score','Objective','Depth_m','CommonScore'};
if height(seeds)>1
    values=seeds{:,vars}; stats=table(vars',mean(values,1)',std(values,0,1)',min(values,[],1)',max(values,[],1)','VariableNames',{'Metrica','Media','DesvEst','Min','Max'});
    disp(stats); writetable(stats,fullfile(out,'estadistica_semillas.csv'));
end
writetable(seeds,fullfile(out,'comparacion_semillas.csv'));
% Figuras ligeras: datos ya guardados si falla el render.
f=figure('Color','w','Name','Convergencia por iteraciones');
subplot(2,2,1); plot(histories{1}.GSIter,histories{1}.GSError,'LineWidth',1.4); grid on; xlabel('Iteraciones GS'); ylabel('Error amplitud');
subplot(2,2,2); plot(histories{1}.R1Iter,histories{1}.Objective,'Color',[.65 .65 .65]); hold on; plot(histories{1}.R1Iter,cummax(histories{1}.Objective),'LineWidth',1.5); grid on; xlabel('Iteraciones R1'); ylabel('Objetivo'); legend('Actual','Mejor acumulado','Location','best');
subplot(2,2,3); plot(histories{1}.R1Iter,100*histories{1}.Capture,'LineWidth',1.4); grid on; xlabel('Iteraciones R1'); ylabel('Captura (%)');
subplot(2,2,4); plot(histories{1}.R1Iter,histories{1}.Score,'LineWidth',1.4); grid on; xlabel('Iteraciones R1'); ylabel('Similitud');
saveas(f,fullfile(out,'A_iteraciones.png'));
if height(mesh)>1
    f=figure('Color','w','Name','Convergencia espacial');
    subplot(2,2,1); plot(mesh.N,mesh.CaptureR0_pct,'o--',mesh.N,mesh.Capture_pct,'o-'); ylabel('Captura (%)'); legend('GS','R1'); grid on; xlabel('N');
    subplot(2,2,2); plot(mesh.N,mesh.ScoreR0,'o--',mesh.N,mesh.Score,'o-'); ylabel('Similitud'); grid on; xlabel('N');
    subplot(2,2,3); plot(mesh.N,mesh.Objective,'o-'); ylabel('Objetivo'); grid on; xlabel('N');
    subplot(2,2,4); plot(mesh.N,mesh.Depth_m,'o-'); ylabel('Profundidad (m)'); grid on; xlabel('N');
    saveas(f,fullfile(out,'B_mallas.png'));
end
if height(seeds)>1
    f=figure('Color','w','Name','Sensibilidad a semillas');
    subplot(1,2,1); plot(seeds.Seed,seeds.CaptureR0_pct,'o--',seeds.Seed,seeds.Capture_pct,'o-'); ylabel('Captura (%)'); xlabel('Semilla'); grid on; legend('GS','R1');
    subplot(1,2,2); plot(seeds.Seed,seeds.ScoreR0,'o--',seeds.Seed,seeds.Score,'o-'); ylabel('Similitud'); xlabel('Semilla'); grid on;
    saveas(f,fullfile(out,'C_semillas.png'));
end
disp(allRows); fprintf('Resultados guardados en %s\n',out);
fprintf('Convergencia del rediseno plano, no validacion del CAD ni de fabricacion.\n');
end

function [rows,gs,hist]=runCase(im,N,seed,nGS,nR1,phaseRef)
lambda=532e-9; k=2*pi/lambda; W=.020; D=1.4; eyeDist=.6; pupilRadius=.0025; De=D+eyeDist;
dx=W/N; x=(-N/2:N/2-1)*dx; dv=lambda*D/W; dve=lambda*De/W; xv=(-N/2:N/2-1)*dv; xe=(-N/2:N/2-1)*dve;
r2=x(:).^2+x.^2; A=double(abs(x(:))<W/2 & abs(x)<W/2); pupil=double(r2<=pupilRadius^2);
C1=exp(-1i*k*r2/(2*D)); C2=exp(-1i*k*(xv(:).^2+xv.^2)/(2*D));
F=@(u) C2.*(fftshift(ifft2(ifftshift(C1.*u)))*N);
B=@(u) conj(C1).*(fftshift(fft2(ifftshift(conj(C2).*u)))/N);
logoW=.05; logoH=logoW*size(im,1)/size(im,2);
assert(max(logoW,logoH)<=.75*N*lambda*D/W,'Plano virtual insuficiente.');
[XV,YV]=meshgrid(xv); T=interp2(linspace(-logoW/2,logoW/2,size(im,2)),linspace(-logoH/2,logoH/2,size(im,1)),flipud(im),XV,YV,'nearest',0); clear XV YV
T=max(T,0); T=T/max(T(:)); target=sqrt(T); target=target*norm(A(:))/norm(target(:));
idx=find(abs(x)<=pupilRadius); M=ceil((N+numel(idx)-1)/128)*128; dif=(idx(1)-N):(idx(end)-1);
criterion=dx*max(abs(dif*dx))/(lambda*eyeDist); assert(criterion<.5,'Muestreo Fresnel insuficiente.');
kernel=zeros(1,M); kernel(mod(dif,M)+1)=exp(1i*k*(dif*dx).^2/(2*eyeDist)); kf=fft(kernel); H=(dx^2/(1i*lambda*eyeDist))*(kf.'*kf); clear kernel kf
Ceye=exp(-1i*k*r2/(2*De)); Ceout=exp(-1i*k*(xe(:).^2+xe.^2)/(2*De));
Fe=@(u) Ceout.*(fftshift(ifft2(ifftshift(Ceye.*u)))*N);
Be=@(u) conj(Ceye).*(fftshift(fft2(ifftshift(conj(Ceout).*u)))/N);
P=@(u) pupilProp(u,H,idx,M,N,false); Pt=@(u) pupilProp(u,H,idx,M,N,true);
L=@(u) Fe(pupil.*P(u)); Lt=@(v) Pt(pupil.*Be(v));
[XE,YE]=meshgrid(xe); Te=interp2(xv,xv,T,XE,YE,'linear',0); clear XE YE
te=sqrt(max(Te,0)); te=te/norm(te(:)); th=target/norm(target(:));
% Igual prueba adjunta, con semilla 7 independiente de la inicializacion.
rng(7); a=A.*exp(2i*pi*rand(N)); b=exp(2i*pi*rand(N)); la=L(a); lb=Lt(b);
lhs=sum(conj(la(:)).*b(:)); rhs=sum(conj(a(:)).*lb(:)); adjErr=abs(lhs-rhs)/max([abs(lhs),abs(rhs),eps]); clear a b la lb
assert(adjErr<1e-8,'Fallo prueba adjunto.');
if N==2048, rng(seed); U=A.*exp(2i*pi*rand(N)); else
    % Centros de celda en la misma apertura fisica, vecino mas cercano.
    ix=max(1,min(2048,round(x/(W/2048)+1025))); U=A.*exp(1i*phaseRef(ix,ix));
end
power=sum(A(:).^2); gsErr=zeros(nGS+1,1); gs=table();
for t=0:nGS
    v=F(U); gsErr(t+1)=norm(abs(v(:))-target(:))/norm(target(:));
    if ismember(t,[40 80 120])
        e=pupil.*P(U); ve=Fe(e); cap=sum(abs(e(:)).^2)/power; sc=score(ve,te);
        row=table(N,seed,t,gsErr(t+1),100*cap,sc,'VariableNames',{'N','Seed','IterGS','ErrorGS','Capture_pct','Score'});
        if isempty(gs), gs=row; else, gs=[gs;row]; end %#ok<AGROW>
        if t==40, U0=U; cap0=cap; sc0=sc; end
        clear e ve
        fprintf('GS %d: error %.5f, captura %.3f %%\n',t,gsErr(t+1),100*cap);
    end
    if t<nGS, U=A.*exp(1i*angle(B(target.*exp(1i*angle(v))))); end
end
clear v target
% Mantener GS40 como inicio para aislar efecto de iteraciones R1.
U=U0; clear U0; weight=.15; best=U; bestJ=-inf; bestIter=0;
obj=zeros(nR1+1,1); captures=obj; scores=obj; rows=table();
for t=0:nR1
    v=L(U); vh=F(U); s=sum(te(:).*abs(v(:))); sh=sum(th(:).*abs(vh(:)));
    obj(t+1)=(s^2+weight*sh^2)/power;
    captures(t+1)=sum(abs(v(:)).^2)/power; scores(t+1)=score(v,te);
    if obj(t+1)>bestJ, bestJ=obj(t+1); best=U; bestIter=t; end
    if ismember(t,[40 80 120])
        eb=pupil.*P(best); vb=Fe(eb); cap=sum(abs(eb(:)).^2)/power; sc=score(vb,te);
        % Mismo paso fisico en todos los planos virtuales y ROI comun.
        roi=abs(xe)<=.030; common=score(vb(roi,roi),te(roi,roi));
        depths=1.4:.05:2.6; axial=zeros(size(depths));
        for j=1:numel(depths)
            z=depths(j); zz=lambda*z/W; xx=(-N/2:N/2-1)*zz; [XZ,YZ]=meshgrid(xx);
            tz=sqrt(max(0,interp2(xv,xv,T,XZ,YZ,'linear',0))); clear XZ YZ
            chirp=exp(-1i*k*r2/(2*z)); vz=fftshift(ifft2(ifftshift(eb.*chirp)))*N;
            axial(j)=score(vz,tz); clear tz chirp vz
        end
        [peak,ip]=max(axial); depth=depths(ip);
        row=table(N,seed,dx*1e6,criterion,adjErr,40,t,bestIter,100*cap0,sc0,100*cap,sc,bestJ,common,depth,peak,'VariableNames',{'N','Seed','dx_um','Sampling','AdjError','IterGS','IterR1','BestIter','CaptureR0_pct','ScoreR0','Capture_pct','Score','Objective','CommonScore','Depth_m','AxialPeak'});
        if isempty(rows), rows=row; else, rows=[rows;row]; end %#ok<AGROW>
        fprintf('R1 %d: mejor iter %d, captura %.4f %%, similitud %.5f, objetivo %.6f, pico %.2f m\n',t,bestIter,100*cap,sc,bestJ,depth);
        clear eb vb
    end
    if t<nR1
        g=Lt(s*te.*exp(1i*angle(v)))+weight*B(sh*th.*exp(1i*angle(vh)));
        U=A.*exp(1i*angle(g+0.1*U)); clear g
    end
end
hist=struct('GSIter',(0:nGS)','GSError',gsErr,'R1Iter',(0:nR1)','Objective',obj,'Capture',captures,'Score',scores);
end

function v=pupilProp(u,H,idx,M,N,adjoint)
p=zeros(M,'like',u);
if adjoint
    p(idx,idx)=u(idx,idx); p=ifft2(fft2(p).*conj(H)); v=p(1:N,1:N);
else
    p(1:N,1:N)=u; p=ifft2(fft2(p).*H); v=zeros(N,'like',u); v(idx,idx)=p(idx,idx);
end
end
function s=score(v,t)
a=abs(v(:)); b=t(:); s=sum(a.*b)/max(norm(a)*norm(b),eps);
end
