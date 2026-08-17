# F08 — Estatística dos zeros: o que "0 violações" pode e não pode afirmar

**Claim auditado:** "zero violações" como evidência de que Lemma A/B e Q8
valem no sistema canônico.

**Método:** análise estatística dos zeros como um problema de limite superior
de taxa (Clopper-Pearson unicaudal, e Poisson 3/n como aproximação) sobre os
contadores reais, com correção pela estrutura de dependência (pares
(economia, eps) correlacionados) e pela cobertura do suporte (F02/F06).

**Números:**

| Instrumento | n (unidades) | Limite superior 95% da taxa de violação |
|---|---|---|
| Censo 27 | 1264 pares (economia, eps) | 0.24% (3/1264) |
| Censo 27 | 509 economias distintas (unidade efetiva) | 0.59% (3/509) |
| Sonda 28 | 2535 pares | 0.12% (3/2535) |
| Sonda C2 (04) | 347 equilíbrios na região do falsificador | 0.86% (3/347) |
| Censo + sonda 28 + sonda C2 | 4146 pares, suportes disjuntos em grande parte | ~0.07% agregado (heurístico) |

**Ressalvas (cada uma reduz o peso do zero):**
1. **Independência é otimista:** 1264 pares vêm de 509 economias; a unidade
   efetiva de amostragem é a economia (o violador histórico C2 é uma
   configuração estrutural, não um ponto). O limite real fica entre 0.24% e
   0.59% no censo.
2. **Amostragem condicional:** os aceitos são uma fração dos tentados
   (14% censo, 8.4% sonda, 1.7% região C2) — o limite vale para a
   distribuição CONDICIONADA à viabilidade, não para a distribuição dos
   primitivos.
3. **Suporte:** o limite vale dentro da caixa amostrada (F02). A região do
   falsificador histórico não era amostrada pelo round 4; a sonda C2
   (F06) passa a amostrá-la com limite 0.86% — 1-2 ordens acima dos números
   headline, e é a região relevante para a Conjectura G.
4. **Múltiplos alvos:** Lemma A, Lemma B, Q8 são três desigualdades
   correlacionadas; sem violações o efeito é desprezível, mas a margem
   individual (chidot min 0.0058 na região C2) é o indicador mais
   informativo que a contagem.

**Conclusão:** "0 violações" sustenta, com 95% de confiança, taxa de violação
<= ~0.2-0.9% dentro de cada suporte amostrado — mas a pergunta certa para a
Conjectura G é se a taxa é 0 na REGIÃO DO FALSIFICADOR (limite 0.86% com a
sonda C2, margens 14x mais finas) e se a fronteira Sdot_V = 0 é cruzável
(F04/F07). O zero do censo sozinho não certifica a Conjectura G; a evidência
conjunta censo + sonda + sonda C2 + refinamentos (F04) é o que carrega o peso.

**Arquivos:** `01-census-coverage-results.json`, `04-c2-region-probe-results.json`.
