# Etapa 11 — Selberg localizado: limiar exato e estabilidade do termo principal

10/12/2026. Continuação da Etapa 10, commit 913f58f4783ca40c7ede4c5d6f51a934ca1dd70b. Suspensa a tentativa de deduzir curvatura de determinantes apenas da geometria complexa. Esta etapa trabalha com a função de Chebyshev theta e não afirma uma consequência inédita da prova de Alpöge. Demonstrações elementares em texto, sem formalização Lean. Nenhuma prova de Legendre ou alegação de prioridade.

## 1. O critério da literatura, conferido no original

D. Bazzanella, Prime numbers between squares, Riv. Mat. Univ. Parma (7) 3* (2004), pp. 159–164.
PDF: https://www.rivmat.unipr.it/fulltext/2004-3s/pdf/07.pdf
Consultadas as páginas 159–163, particularmente a Conjectura 3 (p.160) e a demonstração do teorema (pp.162–163).

Defina theta(x)=sum_{p<=x} log p e J(X,h)=integral_1^X |theta(t+h)-theta(t)-h|² dt.
A hipótese de Bazzanella é

    J(X+Y,h)-J(X,h)=o(hX),

uniformemente para 1<=Y<=sqrt(X) e h de ordem sqrt(X). Seu teorema obtém a densidade esperada de primos entre quadrados assintoticamente, um resultado mais forte que a mera existência. O artigo também recorda o critério de Goldston via uma forma forte da conjectura de correlação de pares, com expansão de J até erro o(hX)+O(X), além do termo de ordem hX. RH isolada não é a hipótese adicional utilizada.

A literatura posterior deve ser considerada: Bazzanella, Primes between consecutive squares and the Lindelöf hypothesis, Period. Math. Hung. 66 (2013), 111–117, https://doi.org/10.1007/s10998-013-1457-y, estuda hipóteses para reduzir conjuntos excepcionais, sem resolver aqui a exigência de eliminar todas as exceções. Chamberland e Straub, Weakening the Legendre Conjecture (2026), https://doi.org/10.1080/00029890.2026.2694309, examinam as potências 2+delta. Não confundimos densidade um, conjuntos excepcionais pequenos ou expoentes superiores a 2 com Legendre completa.

## 2. Um teste suficiente de existência, com constante explícita

Para inteiro n>=1, ponha a=n², b=(n+1)², H=b-a=2n+1, h=n+1 e Y=n. Defina

    E_n = J(a+Y,h)-J(a,h).

Se não houver primo estritamente entre a e b, então theta(t+h)-theta(t)=0 para quase todo t em [a,a+Y]. De fato, (t,t+h] está contido em (a,b), exceto possivelmente o extremo b em um ponto de medida zero. Portanto

    E_n = Y h² = n(n+1)².

Esse é um lema exato e não depende de RH. Assim E_n<n(n+1)² é condição suficiente para a existência de primo. O inverso não é afirmado: a presença de primos não obriga uma cota superior para a energia quadrática completa. Para todo n suficientemente grande, bastaria por exemplo E_n/(ha)<=1, pois o limiar de uma lacuna é E_n/(ha)=(n+1)/n. Um limsup estritamente inferior a 1 também serve. Para a conjectura completa ainda seria necessário fechar a faixa finita.

Para outros h inteiros com 1<=h<H, escolha Y=H-h. Uma janela vazia força energia Yh² e energia relativa E/(ha)=h(H-h)/a. O máximo da última expressão ocorre nos dois inteiros h=n,n+1; escolhemos n+1 para ter Y<=sqrt(a), como na hipótese de Bazzanella. Este é o máximo do limiar RELATIVO a h a, não da energia absoluta.

### Consequência de um controle de segundo termo

Defina B(X,h)=hX[log(X/h)-gamma-log(2pi)] e R(X,h)=J(X,h)-B(X,h). Nos dois pontos X=a e X=a+Y com h fixo, B(a+Y,h)-B(a,h)=O(hY log a)=o(ha), pois Y=n.

Se houver c<1/2 tal que |R(X,h)|<=c hX eventualmente em ambos os pontos para cada n, então

    E_n/(ha) <= 2c+o(1) < 1

para n grande, excluindo janelas vazias. Basta também uma cota unilateral R(a+Y,h)-R(a,h)<=(1-eta)ha para algum eta>0 fixo. Nenhuma dessas condições foi demonstrada. A condição bilateral de constante c<1/2 é apenas suficiente, com hipóteses muito mais fracas que uma assíntota de segundo termo uniforme para todos os X,h, mas não se reivindica novidade. Uma estimativa de ordem O(hX) com constante arbitrária não é suficiente para este argumento.

## 3. Lema de estabilidade: a média global pode esconder lacunas

Trabalhamos com medidas positivas discretas, para distinguir o que pode ser extraído de uma assíntota global sem outras propriedades aritméticas. Dada uma medida mu de pesos positivos e uma medida removida nu<=mu, escreva F_mu(t,h)=mu((t,t+h])-h e J_mu(X,h)=integral_1^X F_mu(t,h)^2 dt. Se nu possui massa M em [1,X+h], então

    |sqrt(J_{mu-nu})-sqrt(J_mu)| <= ||nu((t,t+h])||_{L²([1,X])} <= sqrt(h) M.

Prova: a primeira desigualdade é a desigualdade triangular inversa no espaço L²; a segunda é Minkowski (ou Cauchy–Schwarz e Fubini). Cada átomo de massa w em p contribui w 1_{p-h<=t<p}, com norma L² no máximo w sqrt(h). Somar os átomos dá a cota. Equivalentemente, com d(t)=nu((t,t+h]),

    J_{mu-nu}-J_mu = -2 integral F_mu d + integral d².

O sinal da variação não é determinado pela positividade de nu.

### Aplicação a uma submedida de primos com infinitas janelas vazias

Tome mu=sum_p log(p) delta_p, e remova todos os pesos em (n_j²,(n_j+1)²), onde n_j=2^j, j>=2. Pela desigualdade de Brun–Titchmarsh, a massa removida de cada janela é O(n_j): o número de primos é O(n_j/log n_j), e log p=O(log n_j). Para o uso de BT nesta escala, ver também a desigualdade (2), p.161 do artigo de Bazzanella (2004), acima. A soma geométrica sobre n_j²<=X+h implica M=O(sqrt X) quando 1<=h<=X.

Logo a submedida mu' tem infinitas janelas vazias por construção, e

    |sqrt(J_mu'(X,h))-sqrt(J_mu(X,h))|=O(sqrt(hX)).

Em particular, **condicionalmente** à existência da assíntota global líder

    J_mu(X,h) ~ hX log(X/h)

uniformemente para 1<=h<=X^(1-epsilon), epsilon>0 fixo, temos também

    J_mu'(X,h) ~ hX log(X/h)

na mesma faixa, porque log(X/h)>=epsilon log X. Mais precisamente, sob essa hipótese sobre mu, a diferença relativa à escala hX log(X/h) é O(1/sqrt(log(X/h))). O termo líder é estável mesmo com infinitas lacunas artificiais entre quadrados.

A função acumulada theta' também difere de theta por O(sqrt X). Portanto preserva a assíntota do teorema dos números primos e, se assumida para theta, uma estimativa global de erro do tipo O(sqrt X log² X).

Advertência: esta é uma implicação CONDICIONAL de estabilidade, não uma prova da assíntota de correlação de pares para os primos reais, nem uma construção de uma outra função zeta. A submedida suprime primos reais e não satisfaz as identidades de Euler ou de von Mangoldt da zeta. Ela mostra que a informação do termo dominante da energia global, mesmo junto ao erro acumulado do tipo RH, não exclui lacunas na classe de submedidas considerada, caso a assíntota assumida exista. Não refuta a conjectura de Legendre ou RH, nem permite concluir que RH com outras informações aritméticas seja insuficiente. A estabilidade é de primeira ordem, não da precisão o(hX) que o critério localizado requer.

## 4. Expansão aritmética exata do momento local

Defina w(p)=log p e

    L_{a,Y,h}(p,q)=max(0,min(a+Y,p,q)-max(a,p-h,q-h)).

Esse comprimento é a medida dos t em [a,a+Y] para os quais p e q pertencem simultaneamente a (t,t+h]. Expandindo o quadrado e integrando a soma finita,

    E = Y h² - 2h sum_p w(p)L(p,p)
             + sum_{p,q} w(p)w(q)L(p,q).

A soma dupla inclui diagonais e pares ordenados. Todos os termos estão suportados em a<p,q<a+Y+h (extremos não contribuem em medida). O teste implementado verifica a identidade exatamente para pesos inteiros artificiais. Esta fórmula identifica de modo explícito a correlação local de pares de primos requerida, mas não oferece uma cota independente para ela. Uma tentativa de estimar apenas o termo de pares por um crivo superior e ignorar o termo linear pode perder a margem. Para usar uma relação de Goldston–Montgomery/Languasco–Perelli–Zaccagnini será preciso controlar o erro na diferença entre dois X próximos, não só a assíntota dominante global.

## 5. Execução numérica real

Com Python e NumPy 2.3.5, biblioteca padrão unittest:

    python research/esmeralda/selberg_local_test.py --test
    python research/esmeralda/selberg_local_test.py

Cinco testes passaram (0.011 s). Verificados: comprimento de interseção, expansão da energia com pesos inteiros, identidade e limiar relativo de lacuna, estabilidade L² para remoções finitas, e remoção artificial dos pesos de primos de janelas pequenas. O código usa o fato de que, com a,Y,h inteiros, theta(t+h)-theta(t) é constante em cada intervalo unitário semiaberto; a integração coincide com uma soma sobre t inteiros. Logs e prefixos no teste de primos são de ponto flutuante, sem certificação de arredondamento dirigido.

Crivo até 2048². Para n=16..2047, 2032 janelas consecutivas, 0 janelas sem primos. Valores máximos da razão E_n/[n(n+1)²] por bloco N<=n<2N:

| N | n que maximiza | razão |
|---:|---:|---:|
|16|16|0.131055403|
|32|36|0.250778144|
|64|76|0.140366873|
|128|139|0.149386202|
|256|500|0.070587232|
|512|517|0.076102073|
|1024|1078|0.037366684|

Experimento de remoção isolada, INDEPENDENTE para cada n, não uma simulação da submedida infinita da Seção 3:

| n | razão local após remoção | massa removida | J global antes | J global depois |
|---:|---:|---:|---:|---:|
|64|1|116.663264|551017.917|885093.939|
|128|1|233.087143|4939601.4|7657953.12|
|256|1|587.976333|52861021.4|75898778.1|
|512|1|985.804632|534632027|711992272|
|1024|1|2065.71882|5.01191949e9|6.4959515e9|

A energia local coincide com a de uma janela vazia após remover todos os primos nela. Os números finitos não verificam a assíntota global; a estabilidade condicional é consequência da prova analítica. Hash Git do código executado localmente: 8bde3e586ed681f0118c50b3d82ef0c763a7898b.

## 6. Decisão

A literatura permite substituir a meta de quarto momento da Etapa 06 por um segundo momento localizado. Nesta etapa, o alvo específico para EXISTÊNCIA passou a ter uma constante explícita, e a estabilidade mostra por que a assíntota global líder não fornece a informação suficiente. Não obtivemos uma nova cota de correlações de primos ou de zeros. A próxima tentativa deve identificar uma estimativa aritmética efetivamente localizada para o termo de pares, ou uma transferência quantitativa de correlação de zeros que preserve erros menores que ha em cortes separados por sqrt(a). Referência a examinar: A. Languasco, A. Perelli, A. Zaccagnini, Explicit relations between pair correlation of zeros and primes in short intervals (2012), https://doi.org/10.1016/j.jmaa.2012.04.058. É uma direção de pesquisa, não afirmação de que o resultado citado já dá a cota desejada.

A prova upstream e main não foram alteradas; sem merge, PR upstream ou gasto. Formalização Lean e validação de originalidade continuam pendentes. O progresso atual é a calibração rigorosa do erro necessário e a obstrução condicional para o termo líder global, não a superação dessa barreira.
