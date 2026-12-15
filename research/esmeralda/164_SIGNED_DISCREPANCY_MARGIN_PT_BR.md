# Etapa 164 — Discrepância assinada recíproca: margem polinomial ampliada

15/12/2026. HEAD inicial 65770389e251cc9718a6309c527d3801702dcbbc (163), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 105–106, 145–146, 162–163. Esta rodada retorna à entrada analítica assinada das etapas 105–106, em vez de supor sua validade para cortes maiores. Demonstração em texto, incondicional quanto a RH; sem revisão independente, sem reivindicação de prioridade.

## 1. Lema uniforme

Sejam d,l1,l2 inteiros positivos com d*l_i <= n^0.02 (i=1,2), T em [n²,(n+1)²], 1<=j<=n^0.02. Para qualquer subintervalo J de [n/(2*d*l2), 2*(n+1)/l2],

    sum_{v in J} lambda(v) e(j*T/(d*l1*l2*v)) = O(n^(0.98+o(1))).

A mesma cota vale sem lambda. Com d*l_i<=n^0.001 obtemos 0.976 em vez de 0.98, frequências até n^0.024. Todos os o(1) são uniformes no domínio indicado. A etapa 106 usava 0.99 com d subpolinomial e l_i<=n^0.0005. Não confundir com a 157, que trata discrepância SEM sinal.

## 2. Prova

Em caixa diádica X<=v<=2X, X >= const*n^(1-eps), X<=O(n/l2). Escreva lambda=mu*1_square; trunque a<=n^s na decomposição v=a²m. A cauda é O(X n^-s+sqrt X) por contagem dos múltiplos de a². Para cada a retido, m~Y=X/a², fase C/m com C=j*T/(d*l1*l2*a²). O parâmetro F0=C/Y satisfaz

    const*n^(1-eps) <= F0 <= const*n^(1+k),
    Y >= const*n^(1-eps-2s), Y<=O(n).

O limite inferior usa X<=O(n/l2) e d*l1<=n^eps; o superior usa X>=const*n/(d*l2). Não se pressupõe que d seja subpolinomial. Aqui k é o expoente da frequência. Use W=floor(n^w), mu_L=mu 1_{m<=W}, mu_H=mu-mu_L. Identidade exata de convolução: mu=2 mu_L - mu_L*mu_L*1 + mu_H*mu_H*1, pois mu*1=delta. O termo curto desaparece em m~Y. Tipo I: divisor exterior b<=W², coeficiente O(tau(b)); soma interna de comprimento da escala T1=Y/b>=const*n^(1-eps-2s-2w). Pelo teste de segunda derivada de van der Corput, a cota é O(sqrt(F0)+T1/sqrt(F0)). A economia relativa é no mínimo min(1-eps-2s-2w-(1+k)/2,(1-eps)/2); soma exterior e caixas custam n^o(1).

Tipo II: dois índices de escalas M>=D, MD~Y, D>=W/2 e M>=const*n^((1-eps-2s)/2); coeficientes O(tau), ambos independentes do outro índice. Cauchy-Schwarz no índice maior remove seu coeficiente. A diagonal custa O(n^o(1)/D) relativamente ao quadrado da cota trivial. Fora da diagonal, a fase no índice x~M é C(1/l-1/l')/x, l,l'~D. Seu parâmetro F=|C(1/l-1/l')|/M é comparável a F0|l-l'|/D. Assim F<=O(n^(1+k)) e M/F<=O(Y/F0)<=O(n^eps), mesmo para |l-l'|=1. O intervalo da correlação é a interseção de duas bandas m=xl e xl' em J/a², portanto é um intervalo; sem coeficientes restantes em x.

Aplique a desigualdade de diferenças com R=floor(n^r)<M, extensão por zero, seguida do teste de segunda derivada em f(x+h)-f(x). Para x~M, 1<=h<R, a segunda derivada tem módulo comparável a F*h/M³: de fato (x+h)^-3-x^-3 tem módulo comparável a h/M^4. Isso fornece

    |sum_x e(f(x))|²/M² << 1/R + sqrt(F*R/M³) + sqrt(M/F)/sqrt R.

A soma de h^-1/2 é O(sqrt R). A primeira raiz quadrada é para a correlação; a segunda vem do Cauchy-Schwarz exterior. Logo a economia relativa do Tipo II é pelo menos

    min(w/2, r/4, (3*(1-eps-2s)/2 - (1+k) - r)/8, (r-eps)/8).

Para o regime eps=s=k=.02, r=.19, w=.1: M>=n^.47 a menos de constantes, F<=O(n^1.02); os três termos do quadrado da correlação têm expoentes -.19,-.10,-.085. A economia do Tipo II é .02125; Tipo I .23. Somar a<=n^s usando sum a^-2=O(1) preserva a economia, e a cauda custa n^.98+o(1). Sem lambda, a segunda derivada diretamente no índice v dá economia maior. Para eps=.001,s=k=.024,r=.2,w=.1, o Tipo II economiza .024875, Tipo I .239, a cauda fixa .024. Ambas escolhas satisfazem R<M e Y>>W. Esta prova não precisa da estimativa de fase da 105 como hipótese.

## 3. Transferência para a janela e os padrões da 163

Em banda congelada V_-<=V<=V_+ contida em [n/(2d),2(n+1)], l2|V, l1|U, A<t=dUV<=B, h=B-A, escrever V=l2 v dá exatamente floor(B/(d*l1*l2*v))-floor(A/(d*l1*l2*v)). Multiplique por lambda(l2)lambda(v). Erdős–Turán separadamente nos subconjuntos lambda(v)=+1,-1 (somas exponenciais metade da soma comum mais/menos assinada) com K=floor(n^k) dá discrepância absoluta O(n^(1-k)+n^(1-s+o(1))*log n), pois cada conjunto tem O(n) elementos. Integrar a discrepância para a parte fracionária semiaberta justifica substituir cada resto por 1/2 com o mesmo erro, inclusive resíduos zero. Os 1/2 cancelam. Logo a contagem assinada é

    lambda(l2) h/(d*l1*l2) sum_{V_-/l2 <= v <= V_+/l2} lambda(v)/v + O(n^(0.98+o(1)))

no primeiro regime, ou erro n^.976+o no segundo. Extremos abertos podem ser usados. A soma harmônica tem economia logarítmica arbitrária por TNP clássico para mu e lambda=mu*1_square, pois v>=const*n^.98. Na contagem sem sinal, a soma harmônica é log(V_+/V_-) com erro O(1/(V_-/l2)); multiplicar por h/(d*l1*l2) dá O(1). Congelar sqrt(t) na banda de cada divisor c do padrão da 163 desloca extremos por <=1; como V>=n/d a menos de O(1), cada V deslocado tem O(1) parceiros U. Extremos inteiros em t custam n^o(1). Essa é a entrada de discrepância que faltava rederivar na 163, não uma auditoria integral de todos os seus passos.

Aplicação quantitativa ao orçamento de 163: é permitido escolher alpha=delta=eta=.004 em lugar de .0001, mantendo c0 suficientemente pequeno em função de K (inclusive as restrições da 163). As divisibilidades l_i<=n^(2delta+eta) e d<=n^alpha dão d*l_i<=n^.016<n^.02. A multiplicidade de (d,c,a,e) é n^(alpha+delta+eta+o(1)) como na 163, logo a nova cota acumulada é n^(.992+o(1)), com economia .008. A cauda quadrática melhora de n^(.9999+o(1)) para n^(.996+o(1)). A escolha alternativa alpha=delta=eta=.002 dá erro n^.986+o(1) e cauda n^.998+o(1). Aumentam-se as margens de suporte do crivo e dos padrões; não se declara um valor numérico novo de c0 ou do coeficiente exponencial a da 163, pois dependem também das constantes de Mertens, Shiu e Bonferroni. O novo lema é autônomo; a aplicação ao crivo continua dedução das demais entradas da 163, não validação independente delas.

## 4. Evidências e fontes

Código signed_discrepancy_164.js efetivamente executado duas vezes em V8 nesta rodada, saídas idênticas: {"vaughan":36000,"squareConvolution":6000,"derivative":3240,"floor":36717,"intervals":1476,"zeroResidue":541,"exponentChecks":2}. Commit do código 12d42943a83c16dfe0bc82ae54f0a1528f74e504, blob e6c3fc9a3221d6ab14435ee89cd6fd5e1beff575. Identidade de Vaughan para seis cortes e m<=6000; convolução lambda; comparação exata por BigInt das duas cotas da diferença de segunda derivada (constante C=1), pisos e restos, incluindo divisibilidade exata e soma assinada direta; desigualdades de expoentes para as duas escolhas de parâmetros. Nenhum teste numérico certifica o decaimento assintótico; não foi executado Lean.

Fontes verificadas visualmente: Green–Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), p.1876, lema 4.1, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, p.8, teorema 2.2, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Erdős–Turán, On a problem in the theory of uniform distribution I (1948), p.374, teorema III, https://users.renyi.hu/~p_erdos/1948-02.pdf . O TNP clássico para mu está na p.1864 eq.1.1 de Green–Tao (texto recuperado). A otimização de expoentes é dedução interna, não atribuída a essas fontes.

## 5. Limites

Ganho efetivo: discrepância assinada 0.98 sob d*l_i<=n^.02 e 0.976 sob d*l_i<=n^.001; permite suportes maiores nas expansões e fornece prova autônoma da entrada analítica assinada. Não resolve setores com q grande, semiprimos, quadrados próprios R_Q, nem a desigualdade E_Q/H<2. A ampliação de cortes do crivo não é uma cota pontual global; não se obteve limiar efetivo, revisão independente, certificação Lean ou demonstração de Legendre/RH. Decisão: usar a margem adicional para testar cortes médios sem abandonar a paridade. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
