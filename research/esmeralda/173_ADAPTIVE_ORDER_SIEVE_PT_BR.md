# Etapa 173 — Ordem recíproca adaptativa ao primo marcado; setor rugoso completo de seis fatores

16/12/2026 (Brasília). HEAD inicial dceb5cc346bc5f0a3c7af74d100c3114aa484878 (172), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af confirmada ancestral (175 à frente, zero atrás). Lidas 34–35, 38, 84–85, 170–172. Guia privado v0.0.7 e critérios de evidência consultados. Sem RH, sem alegação de prioridade.

## 1. Resultado pontual

Use A,W,H da 35/84. Para c=1/4, seja U_Q a soma W(t)|A(t)| sobre inteiros na janela aberta, coprimos a Q, com lambda(t)=1, Omega(t)>=6 e P^-(t)>n^c. Então

    limsup_(n->infty) sup_Q U_Q/H <= 595508680616361/10^15 < 0.596.     (1)

A contribuição positiva deste setor de E_Q é portanto também <0.596H assintoticamente, com margem. A etapa 172 tinha domínio c>=13/42 para seis primos; agora c=1/4, incluindo configurações assimétricas (expoentes entre 1/4 e até 3/4, embora a testemunha marcada tenha expoente <=1/2+o(1)). A estimativa da 85 para o mesmo setor, descartados os fatores repetidos e a fronteira de oito fatores, tinha majorante 6*integral_(1/4)^(1/3) log((1-2u)/u) du/u >0.624. Comparamos certificados superiores, não massas reais. A constante obtida não resolve o orçamento global.

## 2. Adaptação da ordem e do nível

Primeiro restrinja a t livre de quadrados com seis fatores. As testemunhas da 171–172 dão |A(t)|<=2/5 sum log p, sobre testemunhas t=d p v', d produto não ordenado de dois primos, dp<=n+1, todos os fatores físicos >n^c. Aplique o mesmo crivo positivo após relaxar o cofator. Em uma caixa finita de expoentes, u e v são extremos superiores de log p/log n e log d/log n, s=u+v. Em caixas relevantes, u>=c, v>=2c, s<=1+2rho+o(1), u<=1/2+2rho+o(1).

Escolha r entre 4 e 9 maximizando

    g(u)=max_{4<=r<=9} [((r+1)u/2-1)/(2 B_r)], B_r=4(2^r-1).

g é contínua, não decrescente e positiva em [c,1/2]; r=8 já garante g(c)>=1/16320. (A desigualdade aqui basta; de fato r=8 dá 1/16320.) Para u<=1/2+2rho+o(1), g<1/50 se rho suficientemente pequeno, pois os seis candidatos têm essa folga em 1/2. Fixe delta>0 menor que metade do mínimo de g; tome rho suficientemente pequeno. Use sigma=(1-s)/2+g(u)-delta, k=2g(u)-delta. Logo sigma>0 (pequena sobrecobertura), sigma<1/8+1/50<c, k>0.

Entrada primária: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Mathematika 43 (1996), 73–107, Teorema 9, DOI 10.1112/S0025579300011608; https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (página 5 conferida visualmente em 16/12). A ordem r é positiva inteira e fixa em cada caixa; não há crescimento de ordem com n. Usando a discrepância da 171 e agregação ponderada da 168, para D=floor(n^sigma) os três expoentes da 172 são, com B=B_r,

    e1=s-k+2sigma=1-delta,
    e2=s+[2-s-(r+1)u/2+k]/B+(2-2/B)sigma
      =1+[1-(r+1)u/2]/B+2g(u)-(2-1/B)delta
      =1-(2-1/B)delta,
    e3=s-u/2+2sigma=1-u/2+2g(u)-2delta<1.

O domínio GR exige 5u+3v+6sigma<6; aqui é 3+2u+6g(u)-6delta<6. A potência de y em GR é positiva, os subintervalos e extremos de caixa são tratados como na 171, as potências próprias removidas no erro e3. Reutilizamos a demonstração de Selberg e a soma de mmc ponderada, não postulamos distribuição de triplas de primos. As folgas são uniformes na malha finita; erros o(H) uniformes em Q e subintervalos. Em particular, manter r=6 para c=1/4 daria (r+1)c/2-1=-1/8, sem g positivo nesse extremo: aumentar apenas a rugosidade da 172 para baixo não funciona.

## 3. Principal e certificado

O mesmo argumento de superníveis e medidas de Mertens da 172, com ordem dos limites n->infty, rho->0, delta->0, dá

    limsup sup_Q M_3/H <= (1/5) integral_{x,y,z>=1/4, x+y+z<=1}
                   dx dy dz / [xy((1-x-y-z)/2+g(z))].          (2)

O coeficiente 1/5 é 2/(5*2!), pois os dois primos de d são não ordenados. g é contínua mesmo nos pontos de troca de r; a escolha da ordem por caixa não produz termo de fronteira. Os fatores físicos repetidos não foram incluídos na multiplicidade; permitir repetições apenas no principal aumenta a soma.

Certifique (2) pela mudança w=1-x-y-z (jacobiano em módulo 1). Malha em x,y de passo 1/256, iniciando em 1/4. Em cada célula com canto inferior x0,y0, integre w em [0,1-x0-y0-c], sobrecobrindo o simplex. Subdivida w em intervalos começando por 1/65536, depois acrescente ceil(10% do extremo em unidades de 2^-20), truncando no limite. Na caixa [w0,w1], o denominador é >= x0 y0 (w0/2+g(max(c,1-x0-y0-2/256-w1))). Isso usa monotonicidade de g e positividade. Multiplique pelo volume da caixa inteira e por 1/5; arredonde para cima cada parcela em unidades de 10^-15. Todos os limites são racionais exatos, sem logaritmo flutuante. O certificado fornece 0.595508680616361.

A 85 para m=3 dá 6J_3(c), J_3(c)=integral_c^(1/3) log((1-2u)/u) du/u. Para comparar, log t>=2(t-1)/(t+1) para t>=1 (derivada da diferença não negativa), e 12(1-3u)/(u(1-u)) é não negativa e decrescente em [1/4,1/3]. Retângulos direitos em 1000 partes, arredondados para baixo em unidades de 10^-15, dão 0.624725389053487 < 6J_3(c). O majorante novo é pelo menos 4.6% menor que aquele certificado (não que a massa real).

## 4. Extensão ao setor completo: oito fatores e repetições

Para t livre de quadrados com oito fatores, a 85 dá limsup M_4/H<= (16/3)J_4(1/4)=0, inclusive a fronteira. Dez ou mais fatores físicos >n^1/4 são impossíveis para n grande. Para todo t não livre de quadrados, rugoso >n^1/4 e na janela aberta (logo não quadrado), se p²|t, então t/p²>1 e é >n^1/4. Assim p<= (n+1)n^-1/8. O número desses t é <= sum_{n^1/4<p<=(n+1)n^-1/8}(H/p²+1)=O(H n^-1/4+n^7/8). Como Omega(t)<=8 para n grande, |A(t)|<=2^8 log((n+1)^2), W limitado, todo setor repetido rugoso é o(H). Isso não é uma estimativa de R_Q para fatores pequenos. Somando as três partes resulta (1), sem usar cancelamento entre elas.

## 5. Evidências executadas e limites

Código adaptive_order_sieve_173.js, corpo run executado duas vezes em V8 com resultados iguais:
{"budgets":2145,"boxes":179206,"upperNumerator":"595508680616361","lowerNumerator":"624725389053487","scale":"1000000000000000"}

A malha de orçamentos (delta=g/4) testa identidades e condições com inteiros exatos; as 179206 caixas são um certificado superior de integração com arredondamento dirigido, não amostra de inteiros físicos. O argumento analítico de folgas e limites não é deduzido da malha. Nenhuma verificação Lean ou revisão independente. As etapas 84,85,168,171–172 são entradas explícitas; não se alega auditoria integral delas.

Decisão: separar regimes pela ordem analítica mínima útil e pela escala do primo marcado, antes de somar, em vez de uma ordem única para todo o setor. O ganho é uma ampliação real da região controlada e melhora certificada frente à 85. Continuam sem solução os semiprimos e fatores pequenos; nenhuma melhora global de R_Q, E_Q/H<2, limiar efetivo ou prova de Legendre/RH. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
