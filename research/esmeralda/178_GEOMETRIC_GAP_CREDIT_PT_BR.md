# Etapa 178 — Crédito geométrico dos intervalos internos das triplas

16/12/2026. HEAD inicial 26274f493dbe1d2807278c4391e0f5074cd53b5d (177), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (180 à frente, zero atrás). Relidas 34–35, 175–177 e código 177; guia privado v0.0.7 consultado. Sem reivindicação de prioridade.

## 1. Lema geométrico incondicional

Sejam seis pesos reais ordenados v1<=...<=v6, L=sum v_i. Escolha uma tripla S de cada par complementar, com soma <= L/2; empate arbitrário. Para os pesos x<=y<=z de S, D_S=L-2(x+y+z). Então o crédito
    C_S=4(y-x)+12(z-y)-9D_S
satisfaz sum_S C_S <= 0. Não exige a condição de pares curtos ou positividade dos pesos. O crédito não é sempre negativo por testemunha.

Prova finita exata: transladar todos os pesos não altera C. Escreva u_j=v_(j+1)-v_j>=0, j=1..5, e v_1=0. As dez triplas T contendo o índice 1 representam os pares complementares; D_T é a forma linear em u com coeficiente na posição j igual a sum_(i>j)(1-2*1_(i in T)). Divida o ortante em cones fechados segundo os sinais dessas dez formas. Em cada cone, para uma escolha fixa de lado nos empates, a soma dos créditos é linear; é suficiente verificar os raios extremos (os cones são poliédricos pontuados; intersectar com sum u=1 dá um politopo compacto). Qualquer raio extremo tem quatro normais independentes ativas entre as cinco coordenadas e as dez formas D_T. Enumerar todos os 1365 subconjuntos de quatro linhas, calcular o vetor de cofatores alternados 4x4, descartar vetor nulo ou de sinal misto, orientar positivamente e dividir pelo mdc dá a tabela completa abaixo. Para cada raio, some o maior dos dois créditos em cada empate, e o crédito da tripla curta nos demais pares. Isso verifica simultaneamente todas as escolhas consistentes do cone, inclusive fronteiras e cones de menor dimensão. O vetor nulo dá zero. A tabela é uma prova por exaustão finita reproduzível (determinantes inteiros pequenos, exatos em Number; sem solver numérico):
    (0,0,0,0,1) : -90
    (0,0,0,1,0) : 0
    (0,0,1,0,0) : 0
    (0,0,1,0,1) : 0
    (0,1,0,0,0) : 0
    (0,1,0,0,2) : -120
    (1,0,0,0,0) : -50
    (1,0,0,0,1) : -20
    (1,0,1,0,0) : -8
    (2,0,0,1,0) : -60
Todos são <=0, provando o lema. Esta construção adiciona um crédito de geometria interna, não apenas uma nova escolha do parâmetro da 177. Em geral o mesmo método caracteriza créditos lineares nos dois intervalos internos e no déficit por desigualdades nos dez raios, com escolhas de empate tratadas pelo máximo.

## 2. Transferência ao setor da 177

Na região rugosa de seis primos distintos, todos os pares são curtos. Pela 175, A<=J_S=min(12x,2L-4D_S,4L-2D_S-12z). Pela 177, para p>=q>0, sum[p J_S^+-2(p-q)(L-5D_S)]>=10q A se A>0. Como sum C_S<=0, para inteiro k>=0,
    40q A_+ <= sum_S [4p J_S^+-8(p-q)(L-5D_S)-q k C_S]_+.
Para A<=0 é trivial; para A>0 segue somando antes de truncar. Isto vale para qualquer escolha de testemunhas nos empates. Escolhemos p=41,q=8,k=3.

Após normalização por log n, L=2+O(1/(n log n)), w=1-x-y-z, a<=b<=c são os logs ordenados de S. C_norm=4(b-a)+12(c-b)-18w=20c+4a-8-10w. O multiplicador da integral (2) de 175 é
    [F_theta_unclipped - k C_norm/48]_+,
onde F_theta_unclipped=(p/q)F-(p/q-1)(1-5w)/3 e F é da 175. Não se trunca F_theta antes de subtrair C_norm. O novo multiplicador é limitado e Lipschitz; dividido pelo maior primo marcado, em z>=1/4, tem variação total O(1). A normalização custa O(1/n) em logs originais por testemunha. Assim a mesma soma parcial, crivo e passagem ao limite da 175–177 se aplicam sob a validade das dependências analíticas 168,171–175, não auditadas integralmente nesta rodada. Não se assume RH. Fonte primária conferida visualmente: Granville–Ramaré, Mathematika 43 (1996), pp.73–107, DOI 10.1112/S0025579300011608, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5, Teorema 9.

## 3. Certificado dirigido

Mesma sobrecobertura e notação da 177. Para os limites inferiores ordenados a<=b<=C, limite superior a_u do mínimo m, e w_hi, seja C0=20C+4a-8-10w_hi (em unidades normalizadas), c_d=a_u se C0>=0 e a caso contrário. Então C_norm/m >= C0/c_d, inclusive quando negativo. Com M,B,a_d da 177, majorar o multiplicador dividido pelo mínimo por
    [16 c_d(p M a_d-(p-q)B a)-q k C0 a a_d]_+/(48 q a a_d c_d).
Multiplicar pelo volume e pelo fator positivo 1/[5 b C(w_lo/2+g(C))], arredondar cada parcela para cima a 10^-15. O código usa unidades inteiras 2^-20 nas coordenadas. A sobrecobertura só usa a desigualdade dentro do simplex e integra uma majorante não negativa em cada caixa inteira.
Resultados certificados para k=0..5: 290801622550423, 288574358512510, 287336929778454, 286933305933165, 287234386036500, 288135158314130 (denominador 10^15).
Para k=3, sob as dependências analíticas anteriores,
    limsup_(n->infty) sup_Q U_Q^+/H <= 0.286933305933165 < 0.287.
Economia de cerca de 1.33% na mesma malha em relação a 177. Não é cota da massa absoluta, nem uma redução da massa observada. O lema geométrico e o certificado integral são independentes da transferência analítica; esta permanece dependente dos passos anteriores.

## 4. Evidência realmente executada

Corpo run de geometric_gap_credit_178.js executado duas vezes em V8, saídas coincidentes:
    {"trials":1365,"rayTable":[["0,0,0,0,1",-90],["0,0,0,1,0",0],["0,0,1,0,0",0],["0,0,1,0,1",0],["0,1,0,0,0",0],["0,1,0,0,2",-120],["1,0,0,0,0",-50],["1,0,0,0,1",-20],["1,0,1,0,0",-8],["2,0,0,1,0",-60]],"synthetic":6764,"positive":6629,"ties":4249,"credits":71889,"params":["0","1","2","3","4","5"],"sums":["290801622550423","288574358512510","287336929778454","286933305933165","287234386036500","288135158314130"],"scale":"1000000000000000","boxes":708292}
Enumeração de cofatores e testes sintéticos em inteiros pequenos exatos; integral em BigInt com arredondamento dirigido. Os 6764 vetores ordenados satisfazem a condição de pares curtos; os testes calculam A diretamente pelas 64 escolhas de subconjunto, a identidade de déficits, o crédito na pior escolha de cada empate, Jensen e a desigualdade agregada também na pior escolha de empate. Não se trata de verificação Lean. Não houve testes novos de primos físicos.

## 5. Decisão e limites

O crédito usa informação dos dois intervalos internos de cada tripla, com uma restrição global provada por cones. A melhora quantitativa é pequena e o parâmetro não é ótimo demonstrado; a família de créditos lineares não elimina o obstáculo nos semiprimos ou nos setores com fatores menores. Priorizar transferência a outros setores, não refinar indefinidamente esta integral. Não houve melhoria de R_Q, auditoria independente das dependências do crivo, cota global E_Q/H<2 ou demonstração de Legendre/RH. Sem force, merge, PR upstream, builds remotos solicitados ou gasto externo.
