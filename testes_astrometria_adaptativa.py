"""Testes numéricos sem rede; a WCS simulada é gnomônica, base zero."""
import unittest
import sys
import types
from pathlib import Path
from zipfile import ZipFile
from datetime import datetime, timezone
from types import SimpleNamespace
from unittest.mock import Mock, patch
import numpy as np
import pandas as pd
import astrometria_mpc as am
from registro_astrometrico import propor, WCSRegistrada
from testes_astrometria_sem_translacao import Header


class WCS:
    has_celestial=True
    def __init__(self, matrix=None, shift=(0,0)):
        self.matrix=np.eye(2) if matrix is None else np.asarray(matrix,float)
        self.shift=np.array(shift,float)
    def pixel_to_world(self,x,y):
        p=(np.column_stack([x,y])-self.shift-[100,100])@self.matrix
        ra,dec=am._unproject(p,359.9999,30)
        return SimpleNamespace(icrs=SimpleNamespace(ra=SimpleNamespace(deg=ra),
                                                      dec=SimpleNamespace(deg=dec)))


class TesteAdaptativa(unittest.TestCase):
    def setUp(self):
        x,y=np.meshgrid(np.linspace(25,175,8),np.linspace(25,175,8))
        self.ref=np.column_stack([x.ravel(),y.ravel()])
        self.w=WCS()
        self.dt=datetime(2023,1,1,tzinfo=timezone.utc)
        self.obj=np.array([100,100],float)
        self.good=np.ones(len(self.ref),bool)
        self.cat=self.catalogo()
    def catalogo(self,bias=(0,0)):
        ra,dec=am._unproject(self.ref-[100,100]+bias,359.9999,30)
        return pd.DataFrame(dict(Source=[str(i+1) for i in range(len(ra))],
                                 RA_ICRS=ra,DE_ICRS=dec,pmRA=0.,pmDE=0.))
    def escolha(self, img, obj, resolver=None, cat=None, ref=True, is_ref=False):
        row={}
        v=am._selecionar_wcs(self.w,img,self.good,obj,self.cat if cat is None else cat,
                             self.dt,self.ref if ref else None,is_ref,resolver,row)
        return v,row
    def test_sem_deslocamento_nao_chama_solver(self):
        resolver=Mock(side_effect=AssertionError('não deveria ser chamado'))
        v,row=self.escolha(self.ref,self.obj,resolver)
        self.assertEqual(row['metodo_wcs'],'WCS original')
        self.assertLess(v['fit']['rms_fit'],1e-7)
        resolver.assert_not_called()
    def test_deslocamento_duas_direcoes_e_shifts(self):
        for delta in (np.array([-.8,-.3]),np.array([.8,.29]),np.array([1.5,.6])):
            resolver=Mock(side_effect=AssertionError('não deveria ser chamado'))
            img=self.ref+delta
            real=self.obj+np.array([.13,-.25]) # movimento real, não removê-lo
            v,row=self.escolha(img,real+delta,resolver)
            self.assertEqual(row['metodo_wcs'],'WCS registrada', row)
            self.assertGreaterEqual(row['n_gaia_teste'],6)
            np.testing.assert_allclose([row['registro_dx_px'],row['registro_dy_px']],delta,atol=1e-8)
            np.testing.assert_allclose(v['obj'],am._world(self.w,real[None,:])[0],atol=1e-10)
            self.assertLess(v['fit']['rms_fit'],1e-7)
            self.assertGreater(row['rms_teste_original'],row['rms_teste_registrada'])
            resolver.assert_not_called()
    def test_raw_melhor_nao_impoe_registro(self):
        delta=np.array([.45,.12])
        # A WCS original tem viés absoluto, compensado neste FITS. Não
        # aplicar registro que piora a validação (não corrigir pelo Gaia).
        v,row=self.escolha(self.ref+delta,self.obj+delta,cat=self.catalogo(delta))
        self.assertEqual(row['metodo_wcs'],'WCS original',row)
        self.assertLess(v['fit']['rms_fit'],1e-7)
    def test_referencia_nunca_transladada_gaia(self):
        cat=self.catalogo((.4,.2))
        v,row=self.escolha(self.ref,self.obj,cat=cat,is_ref=True)
        self.assertEqual(row['metodo_wcs'],'WCS original')
        self.assertAlmostEqual(v['fit']['rms_fit'],np.hypot(.4,.2),places=7)
        self.assertNotEqual(v['fit']['ra_gaia_diagnostico'],v['fit']['ra'])
    def test_rotacao_aciona_independente(self):
        angle=.012
        rot=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
        delta=np.array([.75,-.3])
        img=(self.ref-100)@rot+100+delta
        resolver=Mock(return_value=WCS(rot.T,delta))
        v,row=self.escolha(img,self.obj+delta,resolver)
        resolver.assert_called_once()
        self.assertEqual(row['metodo_wcs'],'WCS independente',row)
        self.assertLess(v['fit']['rms_fit'],1e-7)
        np.testing.assert_allclose(v['obj'],am._world(self.w,self.obj[None,:])[0],atol=1e-10)
    def test_solver_sem_resultado_nao_inventa_posicao_valida(self):
        resolver=Mock(return_value=None)
        v,row=self.escolha(self.ref+[1.3,0],self.obj+[1.3,0],resolver,ref=False)
        self.assertEqual(row['metodo_wcs'],'WCS original')
        self.assertGreater(v['fit']['rms_fit'],1.)
        resolver.assert_called_once()
    def test_teste_nao_entra_no_ajuste(self):
        delta=np.array([.8,.3])
        img=self.ref+delta
        reg=propor(self.ref,img,self.good,self.obj)
        self.assertFalse(reg['motivo'])
        # Alterar apenas as posições reservadas, sem alterar emparelhamento
        # nem ordenação; o deslocamento ajustado deve ficar idêntico.
        img[reg['indices_teste']]+=[.15,.1]
        mod=propor(self.ref,img,self.good,self.obj)
        np.testing.assert_allclose(reg['delta'],mod['delta'],atol=1e-10)
        self.assertGreater(mod['rms_px'],reg['rms_px'])
    def test_contingencias_nao_usadas_no_registro(self):
        good=np.zeros(len(self.ref),bool);good[:10]=True
        self.assertTrue(propor(self.ref,self.ref+[1.,0],good,self.obj)['motivo'])
    def test_orientacao_wcs_nao_presumida(self):
        w=WCS([[-1.5,.6],[.2,1.6]])
        delta=np.array([-.75,.3]);p=np.array([[11.,103.],[97.,53.]])
        np.testing.assert_allclose(am._world(WCSRegistrada(w,delta),p+delta),
                                   am._world(w,p),atol=1e-10)

    def test_exportacao_multibanda_com_referencia_R(self):
        # A WCS realmente resolvida é R, não se pode assumir V. O objeto
        # move-se independentemente do deslocamento fixo das estrelas.
        shifts={'b.fit':np.array([1.3,.4]),'v.fit':np.array([0.,0.]),
                'r.fit':np.array([0.,0.])}
        headers={}; imgs={}; tab=[]; fwhm={}; expected={}
        yy,xx=np.mgrid[:201,:201]
        rng=np.random.default_rng(521)
        for k,(fn,delta) in enumerate(shifts.items()):
            band='fits'+fn[0].upper()+':'+fn
            headers[fn]=Header(SOLWID=201,SOLHEI=201,
                **{'DATE-AVG':f'2023-01-01T01:0{k}:00','TELESCOP':'T','INSTRUME':'CCD'})
            real=self.obj+[k*.2,-k*.1]
            target=real+delta
            expected[fn]=am._world(self.w,real[None,:])[0]
            stars=self.ref+delta
            img=100+rng.normal(0,.1,size=xx.shape)
            for x,y in np.vstack([stars,target]):
                img+=1000*np.exp(-((xx-x)**2+(yy-y)**2)/(2*1.2**2))
            imgs[fn]=img
            tab.append(dict(banda=band,tipo='obj',x=target[0],y=target[1]))
            tab.extend(dict(banda=band,tipo='src',x=x,y=y) for x,y in stars)
            fwhm[band]=2.8258
        astro=types.ModuleType('astropy'); astroio=types.ModuleType('astropy.io')
        fits=types.ModuleType('astropy.io.fits'); aw=types.ModuleType('astropy.wcs')
        fits.getheader=lambda path:headers[Path(path).name.removesuffix('.solved-wcs')]
        fits.getdata=lambda path,header=False: ((imgs[Path(path).name],headers[Path(path).name])
                                                if header else imgs[Path(path).name])
        aw.WCS=lambda h:SimpleNamespace(celestial=self.w)
        astroio.fits=fits
        mods={'astropy':astro,'astropy.io':astroio,'astropy.io.fits':fits,'astropy.wcs':aw}
        form=dict(codigo='G40',designacao='29P',tipo_id='permID',detector='CCD',
                  design='reflector',observador='Teste',medidor='Teste',abertura='.5')
        resolver=Mock(return_value=None)
        with patch.dict(sys.modules,mods),patch.dict(am.os.environ,{'CENTROIDE_MODO':'janela'}):
            data=am.exportar(Path('.'),{'fitsB':['b.fit'],'fitsV':['v.fit'],'fitsR':['r.fit']},
                pd.DataFrame(tab),Path('r.fit.solved-wcs'),5.5,form,
                consulta=lambda *args:self.cat,fwhm_map=fwhm,resolver_independente=resolver)
        resolver.assert_not_called()
        with ZipFile(data) as z:
            rows=pd.read_csv(z.open('astrometria.csv')).set_index('imagem')
            psv=z.read('observacoes.psv').decode().strip().splitlines()[-3:]
        self.assertTrue(rows.status.str.startswith('Validada').all(),rows.alerta)
        self.assertEqual(rows.loc['b.fit','metodo_wcs'],'WCS registrada')
        self.assertEqual(rows.loc['v.fit','metodo_wcs'],'WCS original')
        self.assertEqual(rows.loc['r.fit','metodo_wcs'],'WCS original')
        self.assertTrue((rows.imagem_wcs_referencia=='r.fit').all())
        self.assertEqual(len(psv),3)
        for fn,line in zip(shifts,psv):
            row=rows.loc[fn]
            np.testing.assert_allclose([row.ra,row.dec],expected[fn],atol=3e-7)
            self.assertEqual(row.ra,row.ra_wcs)
            self.assertEqual(row.dec,row.dec_wcs)
            np.testing.assert_allclose([float(line.split('|')[6]),float(line.split('|')[7])],
                                       [row.ra,row.dec],atol=1e-8)
        self.assertNotEqual(rows.loc['b.fit','ra_wcs_original'],rows.loc['b.fit','ra_wcs'])

if __name__=='__main__':
    unittest.main()
