"""Regressões da exportação sem translação Gaia; execute com python -m unittest -v testes_astrometria_sem_translacao.

O teste de exportação usa interfaces FITS/WCS simuladas e catálogo sintético
injetado (sem rede); exerce o código real de centroide, associação, RMS e PSV.
"""
import csv
import io
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np
import pandas as pd
import astrometria_mpc as am
from metadados_fits import ganho_eletronico


class Header(dict):
    def __init__(self, *args, comments=None, **kwargs):
        super().__init__(*args, **kwargs)
        self.comments = comments or {}


class TestAstrometria(unittest.TestCase):
    obj = np.array([359.9999, 40.0])
    pts = np.array([[-50, -50], [-50, 50], [50, -50], [50, 50],
                    [0, -50], [0, 50], [-50, 0], [50, 0]], float)

    def test_rms_inclui_translacao_sem_aplica_la(self):
        # Oito resíduos conhecidos com componentes independentes.
        d = np.array([[.4, .1], [.6, .1], [.4, .3], [.6, .3],
                      [.4, .1], [.6, .1], [.4, .3], [.6, .3]])
        pred = np.column_stack(am._unproject(self.pts, *self.obj))
        ref = np.column_stack(am._unproject(self.pts + d, *self.obj))
        f = am._ajuste(pred, ref, self.obj)
        self.assertEqual(f['ra'], self.obj[0])
        self.assertEqual(f['dec'], self.obj[1])
        self.assertEqual(f['n'], len(d))
        np.testing.assert_allclose([f['dx'], f['dy']], [.5, .2], atol=1e-8)
        np.testing.assert_allclose([f['rms_ra'], f['rms_dec']],
                                   np.sqrt(np.mean(d*d, axis=0)), atol=1e-8)
        self.assertAlmostEqual(f['rms_fit'], np.sqrt(np.sum(d*d)/len(d)), places=8)
        self.assertLess(f['rms_fit_gaia_loo'], f['rms_fit'])
        np.testing.assert_allclose(
            am._project(f['ra_gaia_diagnostico'], f['dec_gaia_diagnostico'], *self.obj),
            [.5, .2], atol=1e-8)
        self.assertNotEqual(f['ra_gaia_diagnostico'], f['ra'])

    def test_ganho_header(self):
        for h, esperado in [
            (Header(), None),
            (Header(EGAIN=1.7, GAIN=900), 1.7),
            (Header(EGAIN='nan'), None),
            (Header(GAIN=900), None),
            (Header(GAIN=2.3, comments={'GAIN': 'CCD gain (e-/ADU)'}), 2.3),
            (Header(EGAIN=-1, GAIN=2.3, comments={'GAIN': 'electrons/ADU'}), 2.3),
            (Header(GAIN=-1, comments={'GAIN': 'e-/ADU'}), None),
            (Header(EGAIN=float('inf')), None),
            (Header(EGAIN='desconhecido'), None),
        ]:
            with self.subTest(h=h):
                self.assertEqual(ganho_eletronico(h), esperado)

    def _exportar(self, dx, dy, ganho=None):
        # Interface simulada WCS: 1 segundo de arco por pixel, gnomônica.
        obj = self.obj
        class WCS:
            def __init__(self, header):
                self.celestial = self
                self.has_celestial = True
            def pixel_to_world(self, x, y):
                ra, dec = am._unproject(np.column_stack([x-90, y-90]), *obj)
                return types.SimpleNamespace(icrs=types.SimpleNamespace(
                    ra=types.SimpleNamespace(deg=ra),
                    dec=types.SimpleNamespace(deg=dec)))
        h = Header({'SOLWID':181, 'SOLHEI':181, 'DATE-AVG':'2023-12-26T19:50:00',
                    'TELESCOP':'Teste sintético', 'INSTRUME':'CCD'})
        if ganho is not None:
            h['EGAIN'] = ganho
        coords = self.pts + 90
        yy, xx = np.mgrid[:181,:181]
        rng = np.random.default_rng(42)
        img = 100 + rng.normal(0, .1, size=xx.shape)
        for x,y in np.vstack([coords,[90,90]]):
            img += 1500*np.exp(-((xx-x)**2+(yy-y)**2)/(2*1.2**2))
        ref = np.column_stack(am._unproject(self.pts + [dx,dy], *obj))
        cat = pd.DataFrame({'Source': [str(i+1) for i in range(len(ref))],
                            'RA_ICRS':ref[:,0], 'DE_ICRS':ref[:,1],
                            'pmRA':0., 'pmDE':0.})
        tab = pd.DataFrame([dict(banda='fitsV:a.fit',tipo='obj',x=90.,y=90.)]+
                           [dict(banda='fitsV:a.fit',tipo='src',x=x,y=y) for x,y in coords])
        form = dict(codigo='G40',designacao='12P',tipo_id='permID',detector='CCD',
                    design='reflector',observador='Teste',medidor='Teste',abertura='.5',
                    ganho='999') # antigo campo ignorado mesmo se enviado
        astro = types.ModuleType('astropy')
        astroio = types.ModuleType('astropy.io')
        astrofits = types.ModuleType('astropy.io.fits')
        astrowcs = types.ModuleType('astropy.wcs')
        astrofits.getheader = lambda path:h
        astrofits.getdata = lambda path,header=True:(img,h)
        astroio.fits = astrofits
        astrowcs.WCS = WCS
        modules={'astropy':astro,'astropy.io':astroio,'astropy.io.fits':astrofits,
                 'astropy.wcs':astrowcs}
        with patch.dict(sys.modules,modules), patch.dict(am.os.environ,{'CENTROIDE_MODO':'janela'}):
            out = am.exportar(Path('.'),{'fitsV':['a.fit']},tab,Path('wcs.fit'),
                             5.5,form,consulta=lambda *args:cat,
                             fwhm_map={'fitsV:a.fit':2.8258})
        with ZipFile(out) as z:
            row = next(csv.DictReader(io.StringIO(z.read('astrometria.csv').decode('utf-8-sig'))))
            psv = z.read('observacoes.psv').decode() if 'observacoes.psv' in z.namelist() else None
            readme = z.read('LEIA-ME.txt').decode()
        return row,psv,readme

    def test_exportacao_sem_ganho_e_sem_translacao(self):
        row,psv,readme=self._exportar(.5,.2)
        self.assertTrue(row['status'].startswith('Validada'),row)
        self.assertEqual(row['metodo_centroide'],'Janela gaussiana')
        self.assertEqual(row['ra'],row['ra_wcs'])
        self.assertEqual(row['dec'],row['dec_wcs'])
        self.assertNotEqual(row['ra'],row['ra_gaia_diagnostico'])
        self.assertAlmostEqual(float(row['rms_fit']),np.hypot(.5,.2),places=3)
        self.assertLess(float(row['rms_fit_gaia_loo']),.001)
        self.assertEqual(row['ganho_e_adu'],'')
        self.assertIn('sem Poisson',row['alerta'])
        self.assertIn('Linhas ADES: 1',readme)
        data=psv.strip().splitlines()[-1].split('|')
        self.assertAlmostEqual(float(data[6]),float(row['ra_wcs']),places=7)
        self.assertAlmostEqual(float(data[7]),float(row['dec_wcs']),places=7)
        self.assertEqual(data[8:10],['',''])
        self.assertAlmostEqual(float(data[10]),float(row['rms_fit']),places=3)

    def test_exportacao_com_ganho(self):
        row,psv,_=self._exportar(.5,.2,ganho=1.9)
        self.assertTrue(row['status'].startswith('Validada'),row)
        self.assertEqual(float(row['ganho_e_adu']),1.9)
        self.assertAlmostEqual(float(row['rmsRA']),np.hypot(float(row['rms_ra']),
                               float(row['sigma_optocentro_ra'])),places=10)
        self.assertAlmostEqual(float(row['rmsDec']),np.hypot(float(row['rms_dec']),
                               float(row['sigma_optocentro_dec'])),places=10)
        self.assertIsNotNone(psv)
        self.assertTrue(all(psv.strip().splitlines()[-1].split('|')[8:10]))

    def test_limite_rms_aplicado_a_wcs_sem_translacao(self):
        row,psv,readme=self._exportar(1.2,.0)
        self.assertEqual(row['status'],'Não validada')
        self.assertGreater(float(row['rms_fit']),1.)
        self.assertLess(float(row['rms_fit_gaia_loo']),.001)
        self.assertIsNone(psv)
        self.assertIn('Linhas ADES: 0',readme)

    def test_psv_rejeita_regressao_translacao(self):
        meta=am.metadados(dict(codigo='G40',designacao='12P',tipo_id='permID',
                          detector='CCD',design='reflector',observador='Teste',
                          medidor='Teste',abertura='.5'))
        with self.assertRaisesRegex(ValueError,'diferentes da WCS'):
            am._psv(meta,[{'ra':100.,'dec':20.,'ra_wcs':100.0001,'dec_wcs':20.}])

if __name__ == '__main__':
    unittest.main()
