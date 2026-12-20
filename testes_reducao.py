"""Testes sintéticos das equações de Gary: python -m unittest -v testes_reducao"""
import unittest
import numpy as np
import pandas as pd
from reducao_cientifica import processar, _transformar_2mass

class TesteReducao(unittest.TestCase):
    def dados(self, mode):
        n=20
        j=np.linspace(11,13,n)
        k=j-np.linspace(0.0,.9,n)
        std=_transformar_2mass(pd.Series(j),pd.Series(k))
        B=std.V.to_numpy()+std['B-V'].to_numpy()
        V=std.V.to_numpy()
        R=std.V.to_numpy()-std['V-R'].to_numpy()
        # Modelos lineares construídos para satisfazer as definições de Gary
        bv=std['B-V'].to_numpy()
        vr=std['V-R'].to_numpy()
        v=V - (1.2 + 0.08*vr)
        b=v + (0.25 + 0.9*bv)
        r=v - (-0.17 + 1.1*vr)
        # Para BV, B-b tem relação própria com BV, compatível com b-v anterior
        # A equação BV usa B-b: reta com inclinação derivada pelo modelo construído
        bm={'fitsB':'b.fit','fitsV':'v.fit','fitsR':'r.fit'}
        chosen=['fitsV']+(['fitsB'] if 'B' in mode else [])+(['fitsR'] if 'R' in mode else [])
        data={x:[bm[x]] if x in chosen else [] for x in ('fitsB','fitsV','fitsR')}
        rows=[]
        for ix,band in enumerate(chosen):
            mags={'fitsB':b,'fitsV':v,'fitsR':r}[band]
            for z in range(n):
                rows.append({'banda':f'{band}:{bm[band]}','tipo':'src', 'x':10+z*15,'y':25+z*8,
                             'j':j[z],'k':k[z], 'flux':1000+10**(-.4*mags[z])})
            # cometa, mesmo índice instrumental em diferentes filtros
            mag_obj={'fitsB':-5.2,'fitsV':-5.7,'fitsR':-6.0}[band]
            rows.append({'banda':f'{band}:{bm[band]}','tipo':'obj','x':420,'y':420,
                         'j':np.nan,'k':np.nan,'flux':1000+10**(-.4*mag_obj)})
            for m in range(30):
                rows.append({'banda':f'{band}:{bm[band]}','tipo':'sky','x':100+m,'y':600,
                             'j':np.nan,'k':np.nan,'flux':1000+(m%5-2)*.1})
        return pd.DataFrame(rows),data

    def test_bvr(self):
        table,d=self.dados('BVR')
        out=processar(table,d)
        self.assertEqual(set(out['Resumo'].grandeza),{'B','V','R','B-V','V-R'})
        self.assertEqual(len(out['Estimativas']),20*5)
        self.assertTrue(np.isfinite(out['Resumo']['media']).all())
        self.assertEqual(set(out['Coeficientes'].coeficiente), {'Tbv','Tvr','Tv'})

    def test_bv(self):
        table,d=self.dados('BV')
        out=processar(table,d)
        self.assertEqual(set(out['Resumo'].grandeza),{'B','V','B-V'})
        self.assertEqual(set(out['Coeficientes'].coeficiente),{'Tbv','Tb'})
        self.assertTrue(np.isfinite(out['Resumo']['media']).all())

    def test_vr(self):
        table,d=self.dados('VR')
        out=processar(table,d)
        self.assertEqual(set(out['Resumo'].grandeza), {'V','R','V-R'})
        self.assertEqual(set(out['Coeficientes'].coeficiente), {'Tv','Tvr'})

    def test_ordem_aleatoria(self):
        table,d=self.dados('BVR')
        ref=processar(table,d)['Resumo'].sort_values('grandeza').reset_index(drop=True)
        shuffled=table.sample(frac=1,random_state=912).reset_index(drop=True)
        actual=processar(shuffled,d)['Resumo'].sort_values('grandeza').reset_index(drop=True)
        np.testing.assert_allclose(ref['media'],actual['media'],rtol=1e-6,atol=1e-6)

    def test_menos_de_12_referencias_permitido(self):
        table,d=self.dados('BV')
        # Mantém só 11 estrelas nas duas bandas.
        src=table[table.tipo=='src']
        remove=src.groupby('banda',sort=False).tail(9).index
        table=table.drop(remove)
        out=processar(table,d)
        self.assertEqual(out['Resumo']['n'].iloc[0],11)

    def test_limite_12_aceito(self):
        table,d=self.dados('VR')
        src=table[table.tipo=='src']
        remove=src.groupby('banda',sort=False).tail(8).index
        table=table.drop(remove)
        self.assertTrue(np.isfinite(processar(table,d)['Resumo']['media']).all())

    def test_desequilibrio_arquivos(self):
        table,d=self.dados('BVR')
        d['fitsB'].append('b2.fit')
        with self.assertRaisesRegex(ValueError,'número de imagens diferente'):
            processar(table,d)

    def test_filtro_cor_com_amostra_11(self):
        table,d=self.dados('BV')
        # Tornar 9 referências inválidas pelo índice J-K.
        bad=(table.tipo=='src') & (table.x<10+9*15)
        table.loc[bad,'k']=table.loc[bad,'j']+0.3
        out=processar(table,d)
        self.assertEqual(out['Resumo']['n'].iloc[0],11)

    def test_rejeicao_discrepantes_sem_alterar_ceu(self):
        table,d=self.dados('BVR')
        # Forçar duas estrelas muito discrepantes, preservando fluxo positivo.
        ident=(table.tipo=='src') & table.x.isin([10+5*15, 10+12*15])
        table.loc[ident & table.banda.eq('fitsB:b.fit'),'flux'] *= 10.0
        out=processar(table,d)
        self.assertLess(out['Resumo']['n'].max(),20)
        self.assertGreaterEqual(out['Resumo']['n'].min(),8)
        self.assertEqual(set(out['Coeficientes'].coeficiente), {'Tvr','Tv','Tbv'})
        self.assertEqual(out['DiagnosticoCeu']['n_regioes'].tolist(),[30,30,30])
        self.assertTrue(np.isfinite(out['Resumo']['media']).all())

    def test_diagnostico_ceu_nao_muda_fluxo(self):
        table,d=self.dados('VR')
        out=processar(table,d)
        self.assertEqual(len(out['DiagnosticoCeu']),2)
        med=out['Medicoes'].loc[out['Medicoes'].tipo=='sky', 'ceu_mediano']
        self.assertTrue(np.isfinite(med).all())

    def test_sem_v(self):
        table,d=self.dados('BVR')
        d['fitsV']=[]
        with self.assertRaises(ValueError): processar(table,d)

if __name__=='__main__': unittest.main()
