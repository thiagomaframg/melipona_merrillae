#!/usr/bin/env python3
"""Gera, a partir dos scripts da 69_final, as cópias para a 75_final trocando só caminhos e o tamanho esperado.
Cada troca tem número de ocorrências conferido. Uso: python3 -I scripts/75_deriva_scripts.py"""
from pathlib import Path

S = Path.home() / 'projetos/asf/seminigra/scripts'


def deriva(velho, novo, trocas):
    t = (S / velho).read_text()
    for a, b, n in trocas:
        assert t.count(a) == n, (velho, a, t.count(a))
        t = t.replace(a, b)
    destino = S / novo
    assert not destino.exists(), destino
    destino.write_text(t)
    print('gerado', novo)


t = (S / '69_tabelas_repeats.py').read_text()
deriva('69_tabelas_repeats.py', '75_tabelas_repeats.py', [('69_final', '75_final', t.count('69_final'))])
t = (S / '69_plot_divergencia.py').read_text()
deriva('69_plot_divergencia.py', '75_plot_divergencia.py',
       [('69_final', '75_final', t.count('69_final')), ('assert G == 870917002, G', 'assert G == 870891931, G', 1)])
t = (S / '69_lift_scaffolds.py').read_text()
deriva('69_lift_scaffolds.py', '75_lift_scaffolds.py', [('69_final', '75_final', t.count('69_final'))])
