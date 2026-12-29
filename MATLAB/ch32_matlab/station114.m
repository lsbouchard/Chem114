function d=station114(id)
% Use the packaged practice measurements. No instrument connection.
% S2 HCl, CV cycle and T9 helium are archived. Other inputs are simulated.
root=fullfile(fileparts(mfilename('fullpath')),'data',id);
assert(strcmp(id,'S7') || isfolder(root),'Choose one of the thirteen station IDs.')
old=path; cleanup=onCleanup(@()path(old)); if isfolder(root), addpath(root,'-begin'); end
getcsv=@(s,n) dlmread(fullfile(root,[s '.csv']),',',n,0);
d=struct();
switch id
case 'C4'
 P=getcsv('demo_runs',0); T=getcsv('demo_traces',0);
 t=T(:,1); d.t=t; d.y=T(:,2); F=cell(8,1);
 for j=1:8
   f=c4fit(t,T(:,1+j),P(j,5:6),P(j,4),.046);
   assert(f.ok); F{j}=f; E(j,1)=f.Einf; tau(j,1)=f.tau;
 end
 d.f=F{1}; d.tau=tau;
 for a=2:6
   f=c4fit(t,d.y,[a 60],P(1,4),.046); d.window(a-1)=f.tau;
 end
 for i=1:3
   r=c4series(P,E,tau,[174 -3],[.020 .400],7.4e-7,30+i*10);
   d.sensitivity(i)=r.Kd; if i==2,d.r=r;end
 end
 blank=c4fit(t,T(:,end),[3 60],0,.046);assert(~blank.ok);
 d.blank=T(:,end);
 % Profile a joint rate model conditional on the two-stage concentrations.
 x=d.r.x; theta=log([d.r.kf d.r.kb]);
 [z,v]=fminsearch(@(w) loss4(w,F,x),theta,optimset('TolX',1e-9));
 d.joint=exp(z); d.rss=v;
case 'C5'
 P=getcsv('demo_runs',1); Y=getcsv('demo_traces',1);
 for i=1:8
   f=c5fit(Y(:,1),Y(:,i+1),P(i,3),P(i,4),P(i,5:6));
   assert(f.ok); d.k(i,1)=f.k;
   if i==1,d.f=f;end
 end
 d.P=P; d.v=d.k.*P(:,3).*P(:,4);
 d.T=P([4 1 5],2)+273.15; d.rate=d.k([4 1 5]);
case 'C6'
 P=getcsv('demo_runs',1); M=getcsv('demo_mass',1);
 for j=1:6
   f=c6fit(M(:,1),M(:,2*j)-M(:,2*j+1),P(j,7:8),P(j,4:6),6);
   assert(f.ok); d.k(j,1)=f.k; d.naive(j,1)=f.naive;
   if j==3,d.f=f;end
 end
 d.T=P(:,3)+273.15;
case 'CV'
 [E,I]=cvread(fullfile(root,'0.004M_KNO3_10mV_sec.txt'),1);
 d.p=cvpeaks(E,I,1,[.21 .46],[.52 .63],[.055 .15]);
 d.E=E; d.I=I*1e6; d.rate=getcsv('rate',1); d.step=getcsv('step',1);
 d.g=cvstep(d.step(:,1),d.step(:,2),[2 20],.068,4,'step');
case 'S2'
 h=getcsv('HCl',0); m=[-5:-1 1:5]';
 rows=[1412 1509 1602 1694 1783 1954 2035 2114 2190 2264]';
 [nu,grid]=s2pick(h,rows);d=s2fit(m,nu,'HX',false);
 d.grid=grid;d.h=h;d.rows=rows;d.dcl=getcsv('DCl',0);
case 'S3'
 P=getcsv('demo_X',0);d.P=P;d.s=P(:,3)-P(:,4)-P(:,5);
 z=s3fit(P,1);d.fit=z.estimates;d.spectra=getcsv('demo_X_spectra',0);
case 'S4'
 P=getcsv('demo_prep',0);A=getcsv('demo_readings',0);
 d=s4runs(P,A,false);d.A=A; d.P=P;
 [d.mu,d.spin]=s4moment(d.meanM(1),P(2,7));
case 'S6'
 S=getcsv('demo_DMB',0);P=getcsv('demo_DMB_prep',0);
 d=s6reduce(S,P,[425 525],430,11.6);d.spectra=S;
 d.other=s6reduce(getcsv('demo_Nap',0),getcsv('demo_Nap_prep',0),[425 525],430,11.6);
case 'S7'
 % Analytic teaching examples, time in microseconds.
 d.R=1.020; d.rel=.005; d.rho=.8;
 d.y=[-9 -5 -3]; d.h=.5;  % milli-absorbance units
 d.tau=[.5 1]; d.u=[.02 .04]; d.corr=.5; % air, nitrogen
case 'S8'
 d=s8fit(fullfile(root,'demo_T.csv'),[2866 2874],false);
 d.B=s8fit(fullfile(root,'demo_B.csv'),[2852 2863 2877 2888],false);
 d.series=getcsv('demo_series',0);
 d.line=s8line(d.series(:,1),d.series(:,2));
case 'T4'
 ids={'CB','ortho','meta'};
 for i=1:3
  [z,s]=t4example(ids{i});f=t4fit(z,s);d.mu(i,:)=f.muD;
  if i==1,d.f=f;end
 end
case 'T9'
 A=getcsv('Helium',1); A=A(1:end-1,:); % isolated trailing zero marker
 assert(all(diff(A(:,1))>0)); d.t=A(:,1);d.x=A(:,2);d.y=A(:,3);
 windows=[135 200;1980 2050];
 for j=1:2
  q=d.t>=windows(j,1)&d.t<=windows(j,2); d.zero(j)=mean(d.y(q));
 end
 d.co2=getcsv('CarbonDioxide',1);d.w=getcsv('windows',1);
 for j=1:size(d.w,1)
   t=d.co2(:,1); ok=t>=d.w(j,1)&t<=d.w(j,2);
   d.points(j,:)=mean(d.co2(ok,2:3),1);
 end
case 'T10'
 previous=rng; restore=onCleanup(@()rng(previous)); rng(114,'twister')
 d.dt=.02;d.D=.2;d.s=.06;
 d.X=[zeros(1,600);cumsum(sqrt(2*d.D*d.dt)*randn(160,600))];
 d.Y=d.X+d.s*randn(size(d.X));
 d.v=diff(d.Y);
 for j=1:12
   R=d.Y(j+1:end,:)-d.Y(1:end-j,:);
   d.msd(j,:)=mean(R.^2,1);
 end
otherwise
 error('Unknown station')
end
end

function v=loss4(w,F,x)
v=0; k=exp(w);
for j=1:numel(F)
 f=F{j}; t=f.t-f.t(1); rate=4*k(1)*x(j)+k(2);
 H=[ones(size(t)),exp(-rate*t)]; e=f.E-H*(H\f.E); v=v+e'*e;
end
end
