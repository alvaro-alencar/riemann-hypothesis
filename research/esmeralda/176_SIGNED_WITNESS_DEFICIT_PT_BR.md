# Etapa 176 — Controle variacional por déficit assinado das testemunhas
16/12/2026. HEAD inicial c2edf01731705456ab6a8c9f5d742800326223e9 (175), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (178 à frente, zero atrás). Relidas 34–35 e 175 (incluindo código e dependências declaradas); guia v0.0.7 consultado. Sem reivindicação de prioridade ou certificação formal.

## 1. Ganho algébrico
Na região da 175 (seis fatores distintos >n^(1/4)), todos os pares são curtos, exatamente dez triplas são curtas. Para L=log t, D_S=L-2 log prod S, temos A=2L-sum_S D_S. Escreva h_S=L/5-D_S, logo sum h_S=A. A 175 dá A<=J_S=min(12x,2L-4D_S,4L-2D_S-12z) para cada tripla curta de logs x<=y<=z. Assim sum J_S^+/10 >= A_+. Para qualquer theta>=1, quando A>0,
    sum_S [theta J_S^+/10 -(theta-1)h_S]_+
       >= theta sum_S J_S^+/10 -(theta-1)A >= A.
Quando A<=0 a desigualdade A_+<=a soma é trivial. Em particular theta=3 fornece
    10 A_+ <= sum_S [3J_S^+-4L+20D_S]_+.       (1)
O ganho NÃO é uma melhoria termo a termo de J_S: redistribui peso das testemunhas perto da fronteira para as distantes, preservando o total por inteiro. Não substitua h_S por sua parte positiva antes de subtrair: isso destruiria a prova.

## 2. Transferência analítica (dependência explícita)
Normalize os logs por log n, w=1-x-y-z>=0. Como L/log n=2+O(1/(n log n)), a 175 dá J_S^+=12 log n F+O(1/n), F=[min(min(x,y,z),(1-2w)/3,(2-w)/3-max(x,y,z))]_+. E h_S= (2/5-2w)log n+O(1/n). Logo (1) usa o multiplicador substituto
    F_3=[3F-2(1-5w)/3]_+ .
É não negativo, limitado e Lipschitz, por ser composição de mínimos/máximos de funções afins. F_3/z tem variação total uniformemente limitada nas caixas da 175, com z>=1/4, e não precisa ser <=1: um limite O(1) basta para soma parcial. Reutilizando exatamente os níveis de crivo, erros e passagem ao limite da 175 (não auditados integralmente nesta rodada), a fórmula integral (2) da 175 permanece válida trocando F por F_3. O fator 1/5 permanece. O setor repetido e o descarte do filtro Q na majorante não negativa são os mesmos da 175. Nenhuma nova hipótese RH.
Entrada primária consultada visualmente: Granville–Ramaré, Mathematika 43 (1996), 73–107, DOI 10.1112/S0025579300011608, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5, Teorema 9 (domínio y<=x^(3/5)/5, expoente 1/[4(2^r-1)]). A presente rodada estabelece a desigualdade algébrica e a economia integral independentemente; a conclusão assintótica utiliza as dependências analíticas das etapas anteriores.

## 3. Certificado exato
Mesma sobrecobertura da 175 em x,y,w, passo 1/512 em x,y, w adaptativo. Seja a<=b<=C a ordenação dos limites inferiores de x,y,z; a_u=min(x_hi,y_hi,z_hi) é limite superior do mínimo real m. Em cada caixa, B=1-5w_hi é limite inferior de 1-5w. Ponha a_d=a_u se B>=0 e a_d=a se B<0. Então (1-5w)/m >= B/a_d (inclusive com sinal negativo). Pela 175 F/m <= M/(3a), M=[min(3a,1-2w_lo,2-w_lo-3C)]_+. Assim
    F_3/m <= [3M/(3a)-2B/(3a_d)]_+.
Multiplique a majorante antiga sem o multiplicador por essa expressão; o denominador restante é 5 b C(w_lo/2+g(C)), com g da 175. Arredonde cada parcela para cima a 10^-15. O certificado é sobrecobertura e não quadratura heurística.

Resultados realmente executados duas vezes em V8, saída idêntica:
    {"old":"383522177644703","upper":"318506521074144","scale":"1000000000000000","boxes":708292,"synthetic":6764,"witnesses":67640,"positive":6629,"strict":0,"physical":1000,"physicalWitnesses":10000}
A integral superior anterior é 0.383522177644703, a nova 0.318506521074144, economia de 16.95% na mesma malha. Portanto, sob a validade das entradas de crivo já demonstradas no percurso, limsup sup_Q U_Q^+/H < 0.319, sem RH. Os testes sintéticos preservam exatamente uma tripla em cada empate complementar; o teste físico usa razões BigInt para comparar exp(10 A) com o produto dos dez fatores positivos exponenciados (1). Podem repetir produtos entre ensaios. O campo strict conta vetores com soma dos novos pesos menor que soma dos J^+; não se exige que isso ocorra sempre. A escolha theta=3 é experimental, não ótima.

## 4. Limites e decisão
A técnica altera a distribuição de testemunhas antes do crivo, não a massa observada; explora identidade assinada exata em vez de somar majorantes independentes. Investigar posteriormente a otimização de theta ou outros créditos assinados cuja soma seja A; não tratar o setor como norma absoluta. Não houve melhora de R_Q, revisão independente do crivo, Lean, nem cota global E_Q/H<2. Legendre e RH permanecem em aberto. Nenhum merge, force, PR upstream, build remoto solicitado ou gasto externo.
