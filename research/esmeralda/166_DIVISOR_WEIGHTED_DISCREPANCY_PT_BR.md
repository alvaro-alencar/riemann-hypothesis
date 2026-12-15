# Etapa 166 — Discrepância ponderada pelo divisor: custo agregado menor

15/12/2026. HEAD inicial b8c5250d5bc1c54d1869ba7537f0d75ae6f3f00b (165), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas integralmente 162–165. A melhoria não é só nova escolha de expoentes: conservamos um peso aritmético no termo crítico e somamos a convolução quadrática antes de tomar o pior caso. Sem RH, sem reivindicação de prioridade e sem revisão independente.

## 1. Lema de discrepância com peso

No domínio da 165, escreva d*l_i<=n^eps, 1<=j<=n^s, T em [n²,(n+1)²], J subintervalo de [n/(2d*l2),2(n+1)/l2]. Seja S a soma de lambda(v)e(jT/(d*l1*l2*v)) em J. Para parâmetros fixos positivos s,w,r com 2w<1-eps-2s e 2r<1-eps-2s, no regime aqui usado,

    |S| << n^o(1) [
      n^(s+2w+(1+s)/2) + n^((1+eps)/2)
      + n^(1-w/2) + n^(1-r/4)
      + n^(15/16+(s+r)/8) / (d^(1/8) l1^(1/8) l2^(13/16))
      + n^(1+(eps-w-r)/8) + n^(1-s) + sqrt(n) ].             (1)

Os fatores n^o(1) são uniformes para parâmetros fixos. A assimetria em l1,l2 é legítima: o índice assinado é v=V/l2. Para sinal no outro bloco troque l1,l2. A versão sem lambda por segunda derivada é menor que os termos não ponderados de (1).

## 2. Prova

Em caixa X<=v<=2X, mantenha X, não apenas sua menor potência possível. Escreva lambda=mu*1_square e v=b²m; trunque b<=n^s. A cauda absoluta O(X n^-s+sqrt X) independe da fase. Para b retido, Y=X/b² e C=jT/(d*l1*l2*b²). F0=C/Y=jT/(d*l1*l2*X) independe de b, com F0>>n^(1-eps), F0<<n^(1+s), e X<<n/l2. W0=floor(n^w), R=floor(n^r). As hipóteses acima garantem W0²<<Y e R<<sqrt Y (inclusive b máximo), logo vale a decomposição de Vaughan usada na 164, com o termo curto ausente.

Tipo I: a soma absoluta, após somar o divisor externo <=W0² e seus coeficientes divisor, é <<n^o(1)(W0² sqrt(F0)+Y/sqrt(F0)). Ao somar b<=n^s, o primeiro termo custa n^s W0² sqrt(F0), o segundo X/sqrt(F0), pois sum b^-2 é limitada. Isso dá os dois primeiros termos de (1).

Tipo II: reaplique a média de distâncias da 165, sem substituir M pela pior potência de n. Em caixas M>=D, MD~Y, D>>W0, temos M>>sqrt Y, M<<Y/W0. As duas raízes (correlação, depois Cauchy-Schwarz exterior) dão

    |TII| << n^o(1) Y [W0^-1/2 + R^-1/4
                  + (F0 R/M³)^(1/8) + (M/(F0 R))^(1/8)].

Com os limites de M, o terceiro termo absoluto é <=Y^(13/16)(F0 R)^(1/8), o quarto <=Y^(9/8)(F0 W0 R)^(-1/8). Somar b usando, respectivamente, sum b^(-13/8) e sum b^(-9/4), ambas convergentes. Não se perde n^(3s/8) pelo pior Y da 165. Os dois primeiros termos usam novamente sum b^-2. Para o terceiro, a substituição EXATA dá

    X^(13/16)(F0 R)^(1/8)
      = X^(11/16) (jT R/(d*l1*l2))^(1/8)
      << n^(15/16+(s+r)/8) d^(-1/8) l1^(-1/8) l2^(-13/16).

Para o quarto, X<=O(n) e F0>>n^(1-eps) dão n^(1+(eps-w-r)/8). Isso conclui (1) incluindo cauda; as caixas diádicas custam n^o(1). A soma comum sem lambda, diretamente pela segunda derivada, é O(sqrt(F0)+X/sqrt(F0)), dominada pelos termos não ponderados. Não se assume distribuição probabilística.

Erdős–Turán com frequências até n^s, nos subconjuntos lambda=±1 como na 164, conserva o peso de (1): a soma harmônica de 1/j introduz apenas log n e o termo de truncagem é O(n^(1-s)). A integração para restos fracionários inclui resíduos zero. O principal assinado é o da 164, com economia logarítmica de qualquer ordem por TNP e Abel. O congelamento da banda custa O(1) por tupla como na 163. Não se afirma economia relativa a um intervalo arbitrariamente curto.

## 3. Soma dos erros do crivo, não apenas lema isolado

Use a notação da 163: d<=n^alpha, a<=n^delta no filtro quadrático sf, e<=n^eta no crivo graduado, a e e livres de quadrados e coprimos. A variável b da prova acima NÃO é o a deste filtro. Em cada parcela da expansão local de r²|UV, o produto das duas divisibilidades contém r²; explicitamente as cinco parcelas são (r²|U),(r²|V),(r|U,r|V), menos (r²|U,r|V),(r|U,r²|V). Para r|UV há três parcelas com produto contendo r. Portanto toda parcela satisfaz

    a² e | l1*l2.

O peso crítico da (1) é <= (d a² e)^(-1/8), também quando o sinal está em U. Somando módulos dos coeficientes (no máximo 5^omega(a), 3^omega(e), divisor de d, multiplicidade de blocos e integração n^o(1)), o termo crítico custa

    n^[(7/8)alpha + (3/4)delta + (7/8)eta + o(1)]

em vez de n^(alpha+delta+eta+o(1)). Isso segue por comparação integral das somas de d^-1/8, a^-1/4, e^-1/8; é peso sobre divisibilidades físicas, não densidade presumida. Nos outros termos mantemos o custo NÃO ponderado alpha+delta+eta. Como d*l_i<=n^(alpha+2delta+eta), use eps=alpha+2delta+eta. Os principais e as demais caudas da 163 mantêm as justificativas anteriores; para transferir a estimativa global de padrões ainda é preciso manter c0 suficientemente pequeno e satisfazer as condições de Shiu, Rankin e Bonferroni daquela etapa. Não foi obtido novo c0 numérico.

Dois regimes explícitos (alpha=delta=eta=t):

- t=.010, eps=.040, s=.040,w=.190,r=.170. O expoente agregado máximo de (1) é .990, incluindo o custo da frequência e das expansões. O termo ponderado isolado tem .98875 (sem peso .99375). A cauda quadrática do filtro custa n^(.990+o(1)); parcela n^(2/3+o(1)) é menor. Comparação com 165 t=.0065: erro .9915, cauda .9935. Melhora simultânea do suporte e dos dois expoentes de erro.
- t=.0135, eps=.054, s=.041,w=.197,r=.184. O expoente agregado máximo é .999625; o termo crítico ponderado é .999375. Sem peso, com esses mesmos parâmetros, esse termo teria expoente 1.006125, não dando o(H). Cauda do filtro .9865. Este regime amplia suporte, mas piora erro agregado em relação ao primeiro; não é melhora simultânea. Não alegamos otimalidade dos parâmetros.

Este é ganho efetivo sobre 165, inclusive um regime em que a cota sem peso falha. Trata os erros da aproximação no setor pequeno de E_Q; não fecha a contribuição de semiprimos grandes, nem resolve a desigualdade E_Q/H<2.

## 4. Evidência executada e referências

Código weighted_discrepancy_166.js, commit 74c62628babddf58c78e89424a086944aa6c0d87, blob ee549c595eb737643e21305a766ba3eb1daa3d6c. O corpo run foi efetivamente executado duas vezes em V8; saídas idênticas. Foram feitas 28 verificações de expoentes/hipóteses, 98 identidades de indicadores locais, 262144 termos de expansões enumerados verificando a²e | l1*l2 (seis primos em todas as 64 partições), 7000 verificações da identidade/cota de monômios em potência 16 (incluindo repetições, d e l1 se cancelam na comparação), 10000 identidades lambda=mu*1_square. Expoentes em unidades 1/80000: máximos agregados 79200 e 79970, sem peso 79500 e 80490, caudas 79200 e 78920. A segunda comparação sem peso é uma falha do orçamento, NÃO contraexemplo ao lema ou a Legendre. Testes finitos não certificam análise assintótica ou Lean.

Fontes primárias consultadas nesta rodada e conferidas visualmente: Green–Tao, Quadratic uniformity of the Möbius function (2008), p.1876, lema 4.1, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, p.8, teorema 2.2, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . Erdős–Turán e estimativa clássica para Möbius são as entradas documentadas na 164; não reivindicamos nova demonstração delas. O novo peso e a agregação são deduções internas.

## 5. Limites e decisão

O novo lema não assume RH; a aplicação ao crivo herda as demais entradas de 163, sem auditoria integral independente. Nenhuma melhora direta dos quadrados próprios R_Q, certificação Lean, limiar efetivo ou prova de Legendre/RH. Decisão: usar a margem para tratar uma classe aritmética ainda descoberta, em vez de repetir otimizações do mesmo expoente sem transferência adicional. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa. Main não foi alvo de escrita.
