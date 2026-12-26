res = resultado['Resumo']
        registros = []
        criticas = resultado['Alertas']
        for numero in sorted(por_exposicao):
            exposicao = res[res['exposicao']==numero].set_index('grandeza')
            linha = {'JD (UTC)':por_exposicao[numero]}
            for indice in ('V','B-V','V-R'):
                linha[indice] = float(exposicao.loc[indice,'mediana']) if indice in exposicao.index else None
                linha['DP('+indice+')'] = float(exposicao.loc[indice,'dp_amostral']) if indice in exposicao.index else None
            for indice in ('V','B-V','V-R'):
                linha['Media('+indice+')'] = float(exposicao.loc[indice,'media']) if indice in exposicao.index else None
                linha['MADn('+indice+')'] = float(exposicao.loc[indice,'mad_normalizado']) if indice in exposicao.index else None
            relevantes = criticas[(criticas.exposicao==numero) & (criticas.nivel=='Atenção')]
            linha['Alerta'] = '; '.join(relevantes.mensagem.astype(str)) if len(relevantes) else ''
            if linha['JD (UTC)'] is None:
                linha['Alerta'] = (linha['Alerta']+'; ' if linha['Alerta'] else '')+'JD ausente no cabeçalho FITS.'
            registros.append(linha)
        saida = pasta / 'reducao_reformulada.xlsx'
        with pd.ExcelWriter(saida, engine='openpyxl') as writer:
            pd.DataFrame(registros).to_excel(writer, sheet_name='Resultados', index=False)
        return send_file(saida, as_attachment=True, download_name='reducao_reformulada.xlsx')
    except (ValueError, KeyError, FileNotFoundError, IndexError) as exc:
        return f'Não foi possível reduzir os dados: {str(exc)}', 400


def main():
    port = int(os.environ.get("PORT",5000))
    # app.run(host="0.0.0.0", port=port)
    app.run(debug=True)


if __name__ == "__main__":
    main()
