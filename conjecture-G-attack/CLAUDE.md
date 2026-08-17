# conjecture-G-attack/

Diretório dos rounds de ataque à Conjectura G / Q8 operacional. Rounds 1-3 (arquivos 01-24) estão arquivados em `outputs/.drafts/_archive/2026-05-05-restart/conjecture-G-attack/` (CLAUDE.md próprio lá, com o mapa completo das frentes e critics).

## Convenção de naming

`NN-round4-{nome}.md` para notes; `NN-round4-{nome}.py` para scripts; `.csv` / `.json` para dados primários.

| Range | Round |
|---|---|
| 01-24 | Rounds 1-3 (arquivados; tag `post-G-attack-round-3`) |
| 25+ | Round 4 — prova de Q8 vetorial operacional na banda $\varepsilon \in [0.1, 0.2]$ via redução a economia efetiva |

## Round 4 — estado

Plano completo: `~/.claude/plans/eu-queria-muito-pensar-refactored-tiger.md`. Fases F0-F6 com gates; entregável principal com hipóteses estruturais puras; certificação computacional aceita como fallback para resíduos em dimensão fixa.

- `25-round4-F0-conventions.md` — decisão de convenções (F2 wage-advanced canônica) + achado de mistura de convenções nos solvers da certificação.
- `25-round4-F0-dictionary.py` — solver de referência WA Convention-B + validação do dicionário efetivo ($\hat B$, $\tilde B$, $W$, $\Sigma_V = p_H W q_H$).
