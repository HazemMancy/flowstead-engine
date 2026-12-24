"""Writes the cases of task M6-1A: V031, V100, V101, V102 (DECISIONS D191). Run from anywhere: python validation/reference/m6_1a_cases.py

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import json,pathlib
W=pathlib.Path(__file__).resolve().parents[2].as_posix()+'/'
B=W+'reference/flowstead/benchmarks/'
def bench(n): return json.load(open(B+n+'/input.json',encoding='utf8'))['flowsheet']
def ref(n): return json.load(open(B+n+'/expected.json',encoding='utf8'))['reference']
def chk(path,exp,src,why,tier='identity',blocking=True,rel=None,abs_=None,minus=None,plus=None):
    t={}
    if rel is not None:t['rel']=rel
    if abs_ is not None:t['abs']=abs_
    c={'path':path}
    if plus:c['plus']=plus
    if minus:c['minus']=minus
    c.update({'expected':exp,'tol':t,'tier':tier,'blocking':blocking,'source':src,'tolReason':why}); return c
def w(name,id,part,title,target,inp,checks):
    d={'id':id}
    if part:d['part']=part
    d.update({'title':title,'milestone':6,'target':target,'input':inp,'checks':checks})
    open(W+f'validation/cases/m6/{name}.json','w',encoding='utf8',newline='\n').write(json.dumps(d,indent=2,ensure_ascii=False)+'\n')
D='docs/DECISIONS.md D191'
# V031
BBL=0.158987294928/86400
fs={'propertyPackage':'Peng-Robinson (PR)','compounds':['Methane','Ethane','Propane','Water'],'saturationFor':[],'objects':[{'id':'s','type':'material_stream','specs':{'temperature':{'si':233.15},'pressure':{'si':3e6},'molarFlow':{'si':1000/3.6}},'composition':{'Methane':.8,'Ethane':.15,'Propane':.05,'Water':0.0}}]}
S='HYSYS V15 readout of the V024 stream (VALIDATION 8.2), Std Ideal Liq Vol Flow {} bbl/d x 0.158987294928 m3 / 86400 s'
R='limit fixed by the M6 coordinator before the result was seen (ruling 1, condition 1)'
w('V031-standard-liquid-volume','V031',None,'Standard ideal liquid volume flow of the V024 stream through solve, against HYSYS','api.solve',{'flowsheet':fs},[
 chk(f'objects.s.phases.{p}.properties.stdLiquidVolumeFlow',v*BBL,S.format(v),R if p!='liquid1' else R+'. Failed: -0.76 %, of which -0.6 % is the liquid fraction of the flash with database constants (0.0539 against 0.0542, the known miss of V024 run 2)','accuracy',p!='liquid1',rel=0.005) for p,v in(('overall',9042),('vapour',8415),('liquid1',626.9))])
# V100
names=['flowsheet-lines','benchmark 16','benchmark 19','benchmark 20','solve-result-06','solve-result-letdown','solve-result-lines']
ch=[]
for n in names:
    ch.append(chk(f'lost[{n}]',0,D,'nothing the app sends or reads may be lost',abs_=0))
    ch.append(chk(f'worst[{n}]',0,D,'the JSON reader is one unit in the last place off (D156)',abs_=1e-14))
w('V100-contract-round-trip','V100',None,'The recorded flowsheets and results of the app through the contract\'s types and back','api.round_trip',{},ch)
# V101 a
st=lambda i,s,c:{'id':i,'tag':i,'type':'material_stream','specs':s,'composition':c}
sp={'temperature':{'si':300.0,'unit':'K'},'pressure':{'si':5e6,'unit':'Pa'},'molarFlow':{'si':1.0,'unit':'mol/s'}}
base={'schemaVersion':1,'propertyPackage':'PR','compounds':['Methane','Propane','Hypo'],'hypotheticals':[{'name':'Hypo','normalBoilingPoint':400.0,'specificGravity':0.75}],
 'saturationFor':[],'transport':{},'interactionParameters':[{'a':'Methane','b':'Propane','kij':0.01}],
 'objects':[st('s',sp,{'Methane':.7,'Propane':.3}),{'id':'v','type':'valve','specs':{'outletPressure':{'si':1e6}}},{'id':'o','type':'material_stream'},st('e',{'pressure':{'si':1e6},'massEnthalpy':{'si':-3.4e6}},{'Methane':.7,'Propane':.3})]
  +[{'id':t,'type':t,'specs':{},'refs':{}} for t in('energy_stream','heater','splitter','component_splitter','tank','pump','compressor','expander','heat_exchanger','pipe_segment','orifice_plate','recycle','set','adjust')],
 'connections':[{'fromObject':'s','toObject':'v'},{'fromObject':'v','toObject':'o'}]}
base['objects'][0]['refs']={}; base['objects'][1]['refs']={}
ix={o['id']:k for k,o in enumerate(base['objects'])}
F=[];ex={}
def f(name,ptr,field,val,said,moves): F.append([name,ptr,field,val]); ex[name]=(said,moves)
for k in('sizingCriteria','documentInfo','solverActive','caseStudies','safety','tables','dynamics','spreadsheet','watch','scenarios','subflowsheets'): f(k,'',k,{},1,0)
f('unknown field','','wibble',1,2,0)
f('schemaVersion 2','','schemaVersion',2,3,0)
f('atmosphericPressurePa','','atmosphericPressurePa',85000.0,1,0)
f('reactions','','reactions',[{'id':'r'}],2,0)
f('blackOils','','blackOils',[{'name':'b','oilSpecificGravity':.85,'gasSpecificGravity':.7,'gasOilRatio':100.0}],3,0)
f('vapourViscosity','','vapourViscosity','lge',2,1)
f('liquidDensity','','liquidDensity','eos',1,0)
f('volumeShift','','volumeShift','pedersen',1,1)
f('enthalpyBasis','','enthalpyBasis','formation',0,0)
f('waterHandling','','waterHandling','free_water',1,0)
f('waterDew','','waterDew',True,1,0)
f('waterContentBasis','','waterContentBasis','dry_gas',1,0)
f('saturationFor','','saturationFor',['s'],0,1)
f('transport.thermalConductivity','/transport','thermalConductivity','pedersenCs',0,1)
f('transport unknown','/transport','viscocity','x',2,0)
f('interactionParameters.kij','/interactionParameters/0','kij',0.02,0,1)
for k in('a12','a21','alpha12'): f('interactionParameters.'+k,'/interactionParameters/0',k,0.3,2,0)
f('hypothetical molecularWeight','/hypotheticals/0','molecularWeight',110.0,1,0)
f('hypothetical smiles','/hypotheticals/0','smiles','CCCCCCC',3,0)
f('hypothetical unknown','/hypotheticals/0','colour','red',2,0)
for k in('x','y','sheet','sizing','equipmentSizing','parent'): f('object '+k,'/objects/0',k,'1',1,0)
f('object unknown','/objects/0','colour','red',2,0)
f('object curve on a valve','/objects/1','curve',{'points':[]},2,0)
f('spec unknown field','/objects/0/specs/pressure','note','x',2,0)
f('connection unknown field','/connections/0','note','x',2,0)
f('stream vapourFraction','/objects/0/specs','vapourFraction',{'si':.5},2,0)
f('stream unknown spec','/objects/0/specs','duty',{'si':1.0},2,0)
f('stream ref','/objects/0/refs','taps','corner',2,0)
f('spec on a calculated stream','/objects/2','specs',{'temperature':{'si':280.0}},2,0)
for k in('ratedCv','valveFl','valveXt'): f('valve '+k,'/objects/1/specs',k,{'si':.5},1,0)
T={'energy_stream':(['energyFlow'],[]),'heater':(['outletTemperature','duty','pressureDrop'],[]),'splitter':(['split1','split2'],[]),'component_splitter':(['split:Methane'],[]),'tank':(['volume'],[]),
'pump':(['outletPressure','pressureRise','efficiency'],[]),'compressor':(['outletPressure','pressureRise','pressureRatio','efficiency'],['efficiencyBasis']),'expander':(['outletPressure','pressureDrop','pressureRatio','efficiency'],['efficiencyBasis']),
'heat_exchanger':(['duty','hotOutletTemperature','coldOutletTemperature','hotPressureDrop','coldPressureDrop','overallUA','heatTransferCoefficient','area','shellPasses'],['flowArrangement']),
'pipe_segment':(['length','innerDiameter','outerDiameter','elevationChange','roughness','increments','heatTransferCoefficient','ambientTemperature','liquidViscosity','gasViscosity','surfaceTension'],['correlation','flowPatternMap','nps','schedule','service']),
'orifice_plate':(['orificeDiameter','pipeDiameter','liquidViscosity','gasViscosity','surfaceTension'],['taps']),'recycle':(['maximumIterations','tolerance'],['method']),'set':(['multiplier','offset'],['targetObject','sourceObject','variable']),
'adjust':(['target','tolerance','minimum','maximum'],['manipulatedObject','manipulatedSpec','controlledObject','controlledProperty','steadyState'])}
for t,(a,b) in T.items():
    for k in a: f(f'{t} {k}',f'/objects/{ix[t]}/specs',k,{'si':1.0},1,0)
    for k in b: f(f'{t} ref {k}',f'/objects/{ix[t]}/refs',k,'x',1,0)
    f(f'{t} unknown spec',f'/objects/{ix[t]}/specs','wibble',{'si':1.0},2,0)
f('pipeSections',f'/objects/{ix["pipe_segment"]}','pipeSections',[{'length':1.0}],1,0)
f('compressor curve',f'/objects/{ix["compressor"]}','curve',{'points':[{'flow':1.0,'head':100.0}],'path':'polytropic'},1,0)
W1='0 nothing said, 1 info, 2 warning, 3 invalid (D191); 1 when a number moves'
c=[]
for n,(a,b) in ex.items(): c+=([] if b else [chk(f'said[{n}]',a,D,W1,abs_=0)])+[chk(f'moves[{n}]',b,D,W1,abs_=0)]
w('V101-request-fields','V101','a, every field','Every field of a flowsheet, known and unknown, is used or named in a message','api.request_fields',{'flowsheet':base,'fields':F},c)
# V101 b benchmark 17
fs=bench('17-liquid-densities'); fs['saturationFor']=[]
c=[]
for r in ref('17-liquid-densities'):
    p=r['path'];water='.w.' in p and 'density' in p
    if water:p=p.replace('liquid1','liquid2')
    c.append(chk(p,r['expected'],'Flowstead benchmark 17: '+r['label'].replace('|','/')+(' (liquid2 here, D108)' if water else ''),
      'the benchmark\'s own limit. Failed: 1007.33 kg/m3, +1.04 %; the value follows HYSYS (1007.307, D66); open with the owner (D191)' if water else 'the benchmark\'s own limit','accuracy',not water,rel=r['tol'].get('rel'),abs_=r['tol'].get('abs')))
w('V101-benchmark-17','V101','b, benchmark 17','Benchmark 17: liquid densities and standard volumes against NIST, IAPWS and GPA 2145','api.solve',{'flowsheet':fs},c)
# V101 c stream keys
C20=['Nitrogen','Carbon dioxide','Hydrogen sulfide','Methane','Ethane','Propane','Isobutane','N-butane','Isopentane','N-pentane','N-hexane','N-heptane','N-octane','N-nonane','N-decane','Cyclohexane','Benzene','Toluene','Ethylbenzene','m-Xylene']
cond=[.7,2,1,70,8,5,1.2,2,1,1,1.4,1.4,1.2,.9,1.5,.3,.2,.4,.2,.4]; cond=[x/sum(cond) for x in cond]
ga=['Nitrogen','Carbon dioxide','Methane','Ethane','Propane','Water']; gz=[.0098,.0196,.8624,.0588,.0294,.02]
P=['Methane','Propane']; hc=['Methane','N-hexane','Water']
S=[['gas','PR',None,P,[.7,.3],300.0,1e6],['two-phase','PR',None,P,[.5,.5],250.0,2e6],['liquid','SRK',None,P,[.1,.9],250.0,5e6],['retrograde','PR',None,P,[.6,.4],300.0,9.5e6],
['bubble point by heating','PR',None,['Methane','N-decane'],[.8,.2],310.927778,27579029.17267344],
['condensate 20','PR',None,C20,cond,300.0,5e6],['condensate 20 gas','SRK',None,C20,cond,480.0,1e6],
['wet gas','PR',None,ga,gz,298.15,3e6],['wet gas, free water','PR','free_water',ga,gz,298.15,3e6],
['three phases','PR',None,hc,[.4,.3,.3],300.0,2e6],['three phases, free water','PR','free_water',hc,[.4,.3,.3],300.0,2e6],
['two liquids','PR',None,hc,[.01,.49,.5],300.0,5e6],['pure propane','PR',None,['Propane'],[1.0],300.0,2e6],['pure water','PR',None,['Water'],[1.0],298.15,101325.0],
['steam tables','IF97',None,['Water'],[1.0],450.0,5e5],['methanol','PR',None,['Methanol','Water'],[.5,.5],300.0,101325.0],['carbon dioxide','PR',None,['Carbon dioxide'],[1.0],320.0,1e7]]
Z='identity of the definitions, docs/M6-DESIGN.md 7.1'
c=[chk('no_answer',0,'D20: a number or a reason, never both, never neither','count',abs_=0),chk('contradictions',0,'ruling 1 on section 4, rule 3, the bubble temperature left out','count',abs_=0),chk('off_line',0,'the PT flash beside each point: one phase on one side, more on the other','count',abs_=0),chk('cp_not_above_cv',0,'thermodynamic identity: Cp above Cv','count',abs_=0)]+[chk(k,0,Z,'rounding of a few operations',abs_=1e-12) for k in('worst_std','worst_h','worst_nu','worst_ratio')]
w('V101-stream-keys','V101','c, stream keys','The stream keys of 7.1 against each other: one to three phases, free water, 20 components, pure fluids, steam tables','api.stream_keys',{'states':S},c)
# V102
fs=bench('18-hypothetical-component'); fs['saturationFor']=[]
c=[chk(r['path'],r['expected'],'Flowstead benchmark 18: '+r['label'].replace('|','/'),'the benchmark\'s own limit','accuracy',rel=r['tol'].get('rel'),abs_=r['tol'].get('abs'),minus=[r['minus']] if 'minus' in r else None) for r in ref('18-hypothetical-component')]
c.append(chk('said[0]',1,D,'every estimate is named (4.5)',abs_=0))
w('V102-benchmark-18','V102','a, benchmark 18','Benchmark 18: a hypothetical from its boiling point, molar mass and SG, against its own inputs and database n-decane','api.solve',{'flowsheet':fs,'said':['C10*: estimated critical temperature']},c)
hy=[{'name':'A','normalBoilingPoint':400.0},{'name':'B','molecularWeight':200.0},{'name':'C','normalBoilingPoint':700.0,'specificGravity':.92,'criticalTemperature':900.0},{'name':'D','normalBoilingPoint':1100.0,'specificGravity':1.02},{'name':'E','normalBoilingPoint':500.0,'density15c':830.0}]
fs={'propertyPackage':'PR','compounds':['Methane']+[h['name'] for h in hy],'hypotheticals':hy,'objects':[{'id':'s','type':'material_stream','specs':{'temperature':{'si':400.0},'pressure':{'si':2e6},'molarFlow':{'si':1.0}},'composition':dict([('Methane',.5)]+[(h['name'],.1) for h in hy])}]}
n=sum(8-len([k for k in h if k not in('name','density15c')]) for h in hy)
w('V102-estimates','V102','b, estimates','Hypotheticals that lack different values: each estimate named, and the same bits with the estimates typed in','api.hypothetical_estimates',{'flowsheet':fs},[
 chk('named',n,'8 values for each hypothetical less those given (4.5)','count',abs_=0),chk('bits_moved',0,D,'the numbers in the message are the ones used',abs_=0),chk('still_estimated',0,D,'nothing is left to estimate',abs_=0)])
