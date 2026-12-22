function run_manuscript_cases(taskPass)
if nargin==0,taskPass='all';end
% Deterministic verification on copies. Physical parameters are not retuned.
auditDir=fileparts(mfilename('fullpath')); taskRoot=auditDir;
runDir=fullfile(auditDir,'simulation'); if ~isfolder(runDir),mkdir(runDir);end
diary(fullfile(runDir,'verification_log.txt')); cd(runDir);
old=get_param(0,'ErrorIfLoadNewModel'); cleanup=onCleanup(@()set_param(0,'ErrorIfLoadNewModel',old));
set_param(0,'ErrorIfLoadNewModel','off'); warning('off','backtrace');
proposed=dir(fullfile(taskRoot,'models/HB_BTB_20260902.slx'));
vr=dir(fullfile(taskRoot,'models/HB_BTB_new2023B0x20140x20140x80010x5E080x6539.slx'));
assert(numel(proposed)==1 && numel(vr)==1,'Expected exactly the two packaged source models.');
labels={'Unlimited','VRFCL','Proposed','CM_only','DM_only','VRFCL_early','Proposed_R3','Proposed_R30','DM_only_R30','Proposed_R30_fine','VRFCL_matched_integer','VRFCL_matched_integer_fine'};
if strcmp(taskPass,'bounded_tuning'),labels={'Proposed_R3','Proposed_R30','VRFCL_matched_trial'};end
if strcmp(taskPass,'closing_checks'),labels={'DM_only_R30','Proposed_R30_fine','VRFCL_matched'};end
if strcmp(taskPass,'integer_comparator'),labels={'VRFCL_matched_integer'};end
for k=1:numel(labels)
 label=labels{k}; caseDir=fullfile(runDir,label);if ~isfolder(caseDir),mkdir(caseDir);end
 if isfile(fullfile(caseDir,'COMPLETE.txt')),fprintf('SKIP_COMPLETE %s\n',label);continue;end
 if startsWith(label,'VRFCL'), f=vr;else,f=proposed;end
 source=fullfile(f.folder,f.name);copy=fullfile(caseDir,f.name);copyfile(source,copy);
 [~,model]=fileparts(copy); cd(caseDir); fprintf('\nCASE_START %s %s\n',label,datestr(now,31));timer=tic;
 try
  load_system(copy); init=get_param(model,'InitFcn'); overrides=struct();
  if strcmp(label,'Unlimited'),set_param(sid(model,2135),'Time','10');overrides.gateStart=10;end
  if strcmp(label,'CM_only'),init=sprintf('%s\nRv=0;',init);overrides.Rv=0;end
  if strcmp(label,'DM_only'),init=sprintf('%s\nLv=0;',init);overrides.Lv=0;end
  if strcmp(label,'VRFCL_early'),set_param(sid(model,2091),'Time','2.0005');overrides.gateStart=2.0005;end
  if strcmp(label,'Proposed_R3'),init=sprintf('%s\nRv=3;',init);overrides.Rv=3;end
  if strcmp(label,'Proposed_R30'),init=sprintf('%s\nRv=30;',init);overrides.Rv=30;end
  if strcmp(label,'VRFCL_matched_trial')
   set_param(sid(model,2091),'Time','2.0005');set_param(sid(model,2095),'Gain','0.57');overrides.gateStart=2.0005;overrides.D=.57;
  end
  if strcmp(label,'DM_only_R30'),init=sprintf('%s\nLv=0;Rv=30;',init);overrides.Lv=0;overrides.Rv=30;end
  if strcmp(label,'Proposed_R30_fine')
   init=sprintf('%s\nRv=30;sample_time=7.5e-6;Ts_Power=5e-6;',init);set_param(model,'MaxStep','5e-6');
   overrides.Rv=30;overrides.sample_time=7.5e-6;overrides.Ts_Power=5e-6;overrides.MaxStep=5e-6;
  end
  if strcmp(label,'VRFCL_matched')
   set_param(sid(model,2091),'Time','2.0005');set_param(sid(model,2095),'Gain','0.75');overrides.gateStart=2.0005;overrides.D=.75;
  end
  if any(strcmp(label,{'VRFCL_matched_integer','VRFCL_matched_integer_fine'}))
   set_param(sid(model,2091),'Time','2.0005');set_param(sid(model,2095),'Gain','0.68');overrides.gateStart=2.0005;overrides.D=.68;
  end
  if strcmp(label,'VRFCL_matched_integer_fine')
   init=sprintf('%s\nsample_time=7.5e-6;Ts_Power=5e-6;',init);set_param(model,'MaxStep','5e-6');
   overrides.sample_time=7.5e-6;overrides.Ts_Power=5e-6;overrides.MaxStep=5e-6;
  end
  set_param(model,'InitFcn',init);
  send=sid(model,1536);tags={'Idc','Iabc1','IpA','InA','IpB','InB','IpC','InC','WF_Np','WF_Nn'};
  manifest=struct('caseLabel',label,'source',source,'version',version,'stopTime',2.25,'overrides',overrides,'signals',struct());
  for j=1:numel(tags)
   blocks=find_system(model,'SearchDepth',1,'BlockType','From','GotoTag',tags{j});
   if isempty(blocks),blocks=find_system(send,'SearchDepth',1,'BlockType','From','GotoTag',tags{j});end
   assert(~isempty(blocks),['Missing signal ' tags{j}]); tap(blocks{1},tags{j});manifest.signals.(tags{j})=blocks{1};
  end
  extra={2081,'V_converter';1331,'V_line';901,'I_dc';2363,'I_CB12';2319,'E_MOV';2317,'I_MOV';2316,'V_MOV'};
  for j=1:size(extra,1)
   try,b=sid(model,extra{j,1});tap(b,extra{j,2});manifest.signals.(extra{j,2})=b;
   catch err,fprintf('OPTIONAL_UNAVAILABLE %s %s\n',extra{j,2},err.identifier);end
  end
  % Each cap measurement is reduced to its exact minimum and maximum before logging.
  caps={'ucpA','ucnA','ucpB','ucnB','ucpC','ucnC'};
  for j=1:numel(caps)
   b=find_system(send,'SearchDepth',1,'BlockType','From','GotoTag',caps{j});assert(~isempty(b));
   ph=get_param(b{1},'PortHandles'); par=get_param(b{1},'Parent');
   for type={'min','max'}
    tag=[caps{j} '_' type{1}]; dest=[par '/Audit_' tag];
    add_block('simulink/Math Operations/MinMax',dest,'Function',type{1},'Inputs','1','Position',[20+100*j -400 70+100*j -370]);
    dh=get_param(dest,'PortHandles');add_line(par,ph.Outport(1),dh.Inport(1),'autorouting','on');tap(dest,tag);
   end
  end
  set_param(model,'SignalLogging','on','SignalLoggingName','audit_logs');
  output=sim(model,'StopTime','2.25','ReturnWorkspaceOutputs','on');
  logs=output.audit_logs;manifest.elapsedSeconds=toc(timer);manifest.initFcn=get_param(model,'InitFcn');
  manifest.solver=get_param(model,'Solver');manifest.fixedStep=get_param(model,'FixedStep');
  block=sid(model,1627);manifest.capExpression=get_param(block,'C');manifest.capValue=slResolve(manifest.capExpression,block);
  manifest.moduleCount=slResolve(get_param(block,'n'),block);
  fb=sid(model,2017);manifest.R_line=slResolve(get_param(fb,'R1'),fb);manifest.L_line=slResolve(get_param(fb,'L1'),fb);manifest.R_fault=slResolve(get_param(fb,'R2'),fb);
  manifest.Vcap0=slResolve(get_param(block,'Vc_Initial'),block);
  save(fullfile(caseDir,'raw_results.mat'),'logs','manifest','-v7.3');
  for j=1:logs.numElements
   ts=logs{j}.Values;t=double(ts.Time(:));d=double(reshape(ts.Data,numel(t),[]));
   % Keep all logged samples in the declared display/analysis interval, without decimation.
   keep=t>=1.95;writematrix([t(keep) d(keep,:)],fullfile(caseDir,[logs{j}.Name '.csv']));
  end
  fid=fopen(fullfile(caseDir,'manifest.json'),'w','n','UTF-8');fwrite(fid,jsonencode(manifest,'PrettyPrint',true),'char');fclose(fid);
  fid=fopen(fullfile(caseDir,'COMPLETE.txt'),'w');fprintf(fid,'Completed %.2f seconds\n',toc(timer));fclose(fid);
  fprintf('CASE_COMPLETE %s %.2f seconds %d signals\n',label,toc(timer),logs.numElements);
 catch err
  fprintf('CASE_ERROR %s\n%s\n',label,getReport(err,'extended','hyperlinks','off'));
  fid=fopen(fullfile(caseDir,'ERROR.txt'),'w','n','UTF-8');fwrite(fid,getReport(err,'extended','hyperlinks','off'),'char');fclose(fid);
 end
 if bdIsLoaded(model),close_system(model,0);end
end
diary off;
end
function name=sid(model,id),name=Simulink.ID.getFullName(sprintf('%s:%d',model,id));end
function tap(block,label)
p=get_param(block,'PortHandles');set_param(p.Outport(1),'DataLogging','on','DataLoggingNameMode','Custom','DataLoggingName',label);
end
