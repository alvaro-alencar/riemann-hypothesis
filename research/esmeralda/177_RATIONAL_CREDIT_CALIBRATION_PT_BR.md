# Etapa 177 — Calibração racional do crédito assinado
16/12/2026. HEAD inicial b93e8d5a514f80f2e6da42d4bc589e063615825c (176), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (179 à frente, zero atrás). Relidas 175–176 e código 176; guia privado v0.0.7 consultado. Sem reivindicação de prioridade.

## 1. Resultado e prova
Mesma região e notação das etapas 175–176. Para seis fatores distintos com todos os pares curtos, dez testemunhas triplas curtas (um representante por empate complementar), D_S=L-2 log prod S, A=2L-sum D_S e J_S=min(12x,2L-4D_S,4L-2D_S-12z) conforme 175. Para inteiros p>=q>0, segue da identidade assinada da 176
    10 q A_+ <= sum_S [p J_S^+ - 2(p-q)(L-5D_S)]_+.
De fato, se A>0, sum J_S^+>=10A e sum 2(L-5D_S)=10A; somar as expressões sem truncamento dá >=10qA. Se A<=0, trivial pela positividade. O coeficiente do crédito não pode depender arbitrariamente de S: a identidade só controla a soma sem pesos. Escolhemos theta=p/q fixo, não uma escolha diferente em cada caixa.

Normalize como na 176: w=1-x-y-z e F=[min(min(x,y,z),(1-2w)/3,(2-w)/3-max(x,y,z))]_+. O substituto geral é
    F_theta=[theta F -(theta-1)(1-5w)/3]_+.
A função é não negativa, limitada e Lipschitz para theta fixo; F_theta/z tem variação total uniforme na região compacta z>=1/4. O erro da normalização continua O_theta(1/n) por testemunha em logs originais. A transferência por soma parcial e crivo segue exatamente a 176 e, portanto, depende da validade das entradas analíticas 168,171–175, não auditadas integralmente aqui. Não se assume RH. Entrada primária conferida visualmente: Granville–Ramaré, Mathematika 43 (1996), pp.73–107, DOI 10.1112/S0025579300011608, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5, Teorema 9 (y<=x^(3/5)/5, expoente 1/[4(2^r-1)]).

O funcional I(theta) da fórmula (2) de 175 com F_theta no numerador é convexo para theta>=1: máximo de zero e função afim em theta, integrado contra medida positiva. Também é convexa a soma de majorantes por caixa antes do arredondamento. Isso motiva busca unidimensional, mas não demonstra ótimo global, nem autoriza minimizar o integrando em theta independentemente de cada testemunha.

## 2. Certificado dirigido
Na mesma malha da 176, a<=b<=C são estatísticas de ordem dos limites inferiores, a_u limite superior do mínimo real, M=[min(3a,1-2w_lo,2-w_lo-3C)]_+, B=1-5w_hi, a_d=a_u se B>=0 e a_d=a caso contrário. Como F/m<=M/(3a) e (1-5w)/m>=B/a_d para m=min(x,y,z), obtemos
    F_theta/m <= [p M a_d -(p-q) B a]_+/(3 q a a_d).
Multiplique por 1/[5 b C(w_lo/2+g(C))] e pelo volume da caixa, arredondando cada parcela para cima a 10^-15; nenhuma aproximação flutuante entra no certificado. A sobrecobertura é a mesma da 176. A constante theta=41/8 foi escolhida entre candidatos racionais após uma exploração numérica não certificada. Resultados certificados (numerador sobre 10^15):
    theta=3:    318506521074144
    theta=5:    290911039850800
    theta=41/8: 290801622550423
    theta=21/4: 290853646472602
    theta=11/2: 291401690508607
Assim, sob a validade das dependências analíticas já indicadas,
    limsup_(n->infty) sup_Q U_Q^+/H <= 0.290801622550423 < 0.291.
Economia de aproximadamente 8,70% sobre 176 na mesma malha, estritamente para a majorante unilateral. Não se reivindica ótimo global de theta.

## 3. Execução e auditoria
Corpo run de rational_credit_calibration_177.js executado duas vezes em V8, saídas coincidentes:
    {"params":[["3","1"],["5","1"],["41","8"],["21","4"],["11","2"]],"sums":["318506521074144","290911039850800","290801622550423","290853646472602","291401690508607"],"scale":"1000000000000000","boxes":708292,"synthetic":6764,"witnesses":67640,"positive":6629}
São 708292 caixas, cinco parâmetros (3541460 avaliações dirigidas); 6764 vetores sintéticos ordenados, 67640 testemunhas, 6629 vetores com A>0. Verificam-se exatamente a identidade, a desigualdade de Jensen e a desigualdade agregada para cada parâmetro, incluindo empates. O código exige reproduzir o certificado de theta=3 da 176. Não houve teste novo com primos físicos nesta etapa, nem auditoria independente da transferência analítica. Testes finitos não substituem prova assintótica.

## 4. Limitações e decisão
A calibração recupera cerca de 0.0277H da majorante anterior, não do valor observado de E_Q. A escolha de theta não é ótima demonstrada; os valores vizinhos indicam rendimento decrescente nesta família. Priorizar créditos estruturalmente diferentes ou outros setores de E_Q em vez de refinar indefinidamente uma única constante. Não há melhoria de R_Q, Lean, cota global E_Q/H<2 ou demonstração de Legendre/RH. Sem force, merge, PR upstream, builds remotos solicitados ou despesa externa.
