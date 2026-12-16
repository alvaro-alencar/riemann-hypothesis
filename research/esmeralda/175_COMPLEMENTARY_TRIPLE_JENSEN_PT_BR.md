# Etapa 175 — Majorante unilateral ótima sob equalização da tripla complementar

16/12/2026. HEAD inicial 4ca971d8474635dd2af8781c06f7621ff813351f (174), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (177 à frente, zero atrás). Relidas 34–35, 86, 125, 136, 139, 141, 173–174. Guia privado v0.0.7 consultado. Esta etapa reconstrói a direção unilateral anunciada na rodada anterior, não presume que o candidato não publicado tenha sido verificado. Sem RH, sem reivindicação de prioridade.

## 1. Resultado

Na notação das etapas 35 e 174, seja U_Q^+ a soma W(t) max(A(t),0) sobre t na janela aberta, (t,Q)=1, lambda(t)=1, Omega(t)>=6 e P^-(t)>n^(1/4). Obtemos

    limsup_(n->infty) sup_Q U_Q^+/H <= 383522177644703/10^15 < 0.384.

A etapa 174 tinha majorante absoluta 0.410511698889036. Na mesma malha desta rodada, sua fórmula dá 0.400019093109254; economia unilateral de cerca de 4.12%. Não se afirma melhoria da massa absoluta ou da massa observada.

## 2. Identidade e equalização

Para seis primos distintos com logs positivos, ponha L=log t. Em nossa região TODOS os pares de fatores têm produto <=n: o complemento contém quatro fatores >n^(1/4), logo seu produto inteiro é >=n+1; t<(n+1)^2 implica que o par é <n+1. Assim todos os singletons também são curtos. Há exatamente dez triplas curtas, uma de cada par complementar, e nenhum subconjunto de quatro ou mais fatores curto. Pela soma alternada sobre divisores,

    A=2L - sum_(S curto, |S|=3) (L-2 log prod S).

De fato o vazio, singletons e pares dão L-4L+5L=2L. Equivalentemente a última soma é metade da soma dos módulos sobre as vinte triplas.

Fixe uma tripla curta de logs x<=y<=z, s=x+y+z, D=L-2s>=0. A tripla complementar tem logs h1,h2,h3 de média u=(L-s)/3. Os outros nove pares complementares de triplas são representados unicamente por uma escolha de dois elementos da tripla fixa e um elemento da complementar. Por convexidade de |.|,

    A <= L+2s - 3 sum_(v in {x,y,z}) |L-2(s-v+u)| =: J.

Essa cota é exata no modelo de pesos se os três complementares são iguais e todos os pares são curtos (não alegamos que a configuração igualada sempre seja admissível, nem que primos distintos a atinjam). A desigualdade de Jensen não pressupõe admissibilidade da equalização.

Ponha q=(L-2D)/6. A identidade J=12[q-sum_v(q-v)_+] decorre de |r|=r+2(-r)_+ e s=(L-D)/2. Para três coordenadas, q-sum(q-v)_+ é o mínimo sobre todos os subconjuntos I de (1-|I|)q+sum_(v in I)v. O vazio dá q; singletons dão x; pares dão s-z-q=(2L-D)/6-z; a tripla dá s-2q=(L+D)/6>=q. Portanto

    A_+ <= J_+ = [min(12x, 2L-4D, 4L-2D-12z)]_+.       (1)

Em particular, já em cada testemunha preservamos a cota 12 min S da etapa 174, mas ganhamos onde a tripla está distante da fronteira ou possui um maior primo desequilibrado. Nenhum sinal de A foi suposto.

Normalize os logs por log n, escreva w=1-x-y-z>=0 e substitua L/log n por 2. Como L=2 log n+O(1/n), a função mínimo é Lipschitz e o erro absoluto por testemunha nos logs originais é O(1/n). O limite (1) se escreve como A_+ <= 12 log n F(x,y,z)+O(1/n), com

    F=[min(min(x,y,z), (1-2w)/3, (2-w)/3-max(x,y,z))]_+.

Somar sobre as dez testemunhas e dividir por dez, como na 174, custa O(1/n) por inteiro, o que é o(H) no total ponderado. F<=min(x,y,z). Nenhuma divisão por número esperado de testemunhas.

## 3. Transferência ao crivo

Reutiliza-se a discrepância de 168, 171–174, com g(u)=max_(4<=r<=9) (((r+1)u/2-1)/(2 B_r)), B_r=4(2^r-1). Entrada primária: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Mathematika 43 (1996), 73–107, DOI 10.1112/S0025579300011608, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (Teorema 9 visualizado nesta rodada). O domínio y<=x^(3/5)/5 e o expoente 1/[4(2^r-1)] sobre x/y^((r+3)/2) foram conferidos. As dependências internas não foram auditadas integralmente de forma independente.

Marque o maior primo p da tripla (z). Para os outros dois primos fixos, o multiplicador da soma ponderada por log p é F(x,y,z)/z, não negativo e <=1. Em z>=1/4, F é máximo/mínimo de um número fixo de funções afins; o multiplicador tem variação total O(1) uniforme em x,y nas caixas compactas, inclusive extremos e mudanças de ramo. Soma parcial preserva os erros uniformes para subintervalos da 174. Os mesmos expoentes e1,e2,e3, condição GR e nível sigma da 173–174 são admissíveis; nenhuma nova ordem analítica é usada. O principal por testemunha troca log min S por log n F. A mesma passagem de Mertens e superníveis de W, com os limites sucessivos n->infty, rho->0, delta->0, fornece

    limsup sup_Q U_Q^+/H <= (1/5) integral_(x,y,z>=1/4, x+y+z<=1)
                   F(x,y,z) dx dy dz / [xyz (w/2+g(max(x,y,z)))].   (2)

O fator 1/5 é (12/10)/6 da simetrização, não uma estimativa da incidência. O filtro Q é descartado apenas na majorante não negativa. A região repetida é o(H) pela contagem de 174, e oito fatores físicos >n^(1/4) são impossíveis por separação em dois produtos inteiros >n. Assim a passagem não exige uniformidade de A_Q em Q móvel.

## 4. Certificado racional

Mude para x,y,w, jacobiano de módulo 1. Malha com passo 1/512 em x,y, w adaptativo da 174 (primeiro passo 1/65536, depois ceil(10% do extremo em unidades 2^-20)). Sobre-cubra o simplex. Se a<=b<=C são as estatísticas de ordem dos limites inferiores x0,y0,z0=max(1/4,1-x0-y0-2/512-w1), então min(x,y,z)>=a, max>=C. Como F/min<=1, também

    F/min <= min(1, [(1-2w0)/3]_+/a, [(2-w0)/3-C]_+/a).

Use este multiplicador na majorante da 174, cujo integrando após cancelamento do menor fator é 1/[5 b C(w0/2+g(C))]. Arredonde cada caixa para cima a 10^-15. Esta é uma sobrecobertura não negativa, incluindo as partes exteriores ao simplex; não uma quadratura aproximada sem erro controlado.

## 5. Evidência e decisão

Código complementary_triple_jensen_175.js, corpo run executado duas vezes em V8 com saída idêntica, antes da criação da árvore:

    {"old":"400019093109254","upper":"383522177644703","scale":"1000000000000000","boxes":708292,"zero":0,"synthetic":6764,"witnesses":71889,"strict":20200,"physical":1000,"physicalWitnesses":10000,"positive":1000}

As caixas certificam as duas integrais com BigInt; os vetores inteiros ordenados satisfazem a condição dos pares, incluem empates e verificam Jensen e a identidade de mínimos. As testemunhas sintéticas incluem ambos os lados de um empate. Os produtos físicos (podem repetir entre ensaios) são de seis primos distintos, filtrados para todos os pares curtos. Para A>0, verificam-se exatamente as três desigualdades exponenciadas de (1): exp A<=p_min^12, exp A<=d^8/t^2 e exp A<=t^2 d^4/p_max^12, d=prod S. Para A<=0 a desigualdade positiva é automática. Testes finitos não provam GR, Mertens, os erros do crivo, ou a assíntota. Não houve Lean nem revisão independente.

Decisão: conservar a parte unilateral e o mínimo geométrico antes do crivo, não tentar reduzir a norma absoluta quando contribuições negativas são favoráveis. A etapa 38 já dá sinal não positivo de quatro primos distintos; a 141 mostra a exceção dos repetidos, portanto não se refaz esse setor como se fosse novo. O ganho desta rodada é limitado à região rugosa de seis fatores; não melhora R_Q global, não fecha E_Q/H<2, não prova Legendre nem RH. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
