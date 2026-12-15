# Etapa 162 — Cancelamento assinado por padrão exato na faixa externa polinomial

15/12/2026. HEAD inicial 47112aa19d9a1cd9fccc41892c0e4598a7b548c5 (161); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 52, 77, 79–81, 105–107, 121, 123, 147, 150, 156–158, 160–161. Voltamos da norma absoluta auxiliar para a soma física assinada. Dedução das entradas internas 105–107, ainda sem revisão independente integral. Sem RH.

## 1. Resultado

H=2n+1, L=log n, W=30v²(1-v)² na janela aberta, A(t) da 35. Fixe 0<theta<1 e Y=n^beta, beta>0 suficientemente pequeno. Para t livre de quadrados, seja d(t) o produto de TODOS os fatores primos <=Y de t. Considere padrões d com pelo menos dois fatores, cujos dois menores primos p<q satisfazem Y^theta<q<=Y. Para Q primorial arbitrário (inclusive móvel), defina

    M_d = sum_{t na janela, sf(t), d(t)=d, (t,Q)=1, lambda(t)=1} W(t) A(t).

Existem c>0 e C_theta>0 tais que, para beta suficientemente pequeno em função de theta,

    limsup_{n->infty} sup_{Q primorial} sum_d |M_d|/H
         <= C_theta exp(-c beta^(-1) log(1/beta)).                (1)

Primeiro fixe theta e beta; depois tome n->infty. A cota vale para qualquer seleção de padrões completos, inclusive escolhida após observar a janela, e para qualquer coeficiente de módulo <=1 dependente de d. NÃO é cota de sum_t W|A(t)|, nem permite selecionar arbitrariamente t dentro de um mesmo padrão, nem restringir a paridade dos dois blocos individualmente. É sobre inteiros reais, não o modelo de Euler da 158. Não se exige p>Y^theta (p pode ser pequeno). Sem restrição final de produto d<=n^alpha. O ganho sobre 107 é granularidade do padrão completo, não um aumento do expoente já conhecido de cancelamento por duas âncoras; sobre 81, não exigimos rugosidade inicial até Y^theta e controlamos o caso de um primo abaixo desse corte. Não alegamos que seja melhor que 81 em todas as demais direções.

## 2. Projetor exato com a paridade residual

Ponha d=pq m, e t=dUV. Para todo t sf com padrão d, defina

    B_d(t)=sum_{c|m} sum_{UV=t/d} lambda(c)lambda(U)
              tau(log(c² U/(m V))),
    tau(x)=max(0,min(2log p,log(pq)-|x|)).

Por agrupamento de quatro divisores em torno de p,q (147,150), B_d(t)=A(t) quando lambda(t)=1. Para os demais t, trocar simultaneamente c por m/c e U por V preserva tau e multiplica o sinal por lambda(m)lambda(UV)=lambda(t), pois lambda(pq)=1. Logo B_d(t)=0 para lambda(t)=-1. Assim B_d(t)=1_{lambda(t)=1}A(t) sem precisar estimar a correlação de DOIS sinais. Em particular |B_d(t)|<=2^(omega(t)-1)log p. A soma por d de B_d(t) com W, sf e P^-(UV)>Y é exatamente M_d. Como Q primorial, (t,Q)=1 equivale a p>z onde z é seu último primo (z=1 se Q=1); basta retirar os padrões com p<=z. Isso não exige estimativa uniforme no tamanho de Q.

## 3. Padrões de produto controlado

Fixe alpha=delta=eta=10^(-4), beta<=alpha/8 e d<=n^alpha. Use o projetor ANTES de tomar módulos por padrão. Em cada c|m, camada 0<=s<2log p, a banda de U é

    sqrt(t)e^(s/2)/(pq c)<U<sqrt(t)e^(-s/2)/c.

Congele sqrt(t) em n; cada fronteira move no máximo 1, com O(1) parceiros por valor pois dU>=n-O(d). Banda dentro de [n/d,n], largura logarítmica log(pq)-s. Para qualquer supernível do kernel (intervalo de comprimento h<=H) e l1|U,l2|V, use a contagem assinada por lambda(U) da 106 §2–3, trocando a nomenclatura dos blocos. Divisibilidades abaixo satisfazem l_i<=n^(2delta+eta)=n^.0003 e d l_i<=n^.0004; na fase recíproca as caixas de índice assinado têm X>=n^.9995 e parâmetro F0 entre n^.999 e n^1.011 nas frequências <=n^.01, como em 106. Logo o mesmo argumento tipo I/II dá discrepância O(n^(.99+o(1))). O principal assinado é lambda(l1) h/(d l1 l2) vezes a soma de lambda(j)/j na banda U/l1; por TNP clássico de Möbius, lambda=mu*1_square e Abel, essa soma é O_A(L^-A) para todo A fixo, uniformemente. O principal sem sinal é h(log(pq)-s)/(d l1 l2). Congelamento de fronteiras e extremos inteiros absorvidos no resto. Reutilizamos esse lema interno, não afirmamos uma nova prova autônoma.

Imponha P^-(UV)>Y por Bonferroni graduado de 107 §2, agora com o corte Y, não q. Blocos (Y^(2^(-j-1)),Y^(2^(-j))], r_j=# primos do bloco que dividem UV, k0=2 floor(eta/(8beta)), k_j=k0+2j. P_j=sum_{i<=k_j}(-1)^i binom(r_j,i), P=prod P_j; para I=1_{P^-(UV)>Y},

    0<=P-I<=B=sum_j binom(r_j,k_j)prod_{i!=j}P_i.

Suporte e<=n^eta, pois (2k0+4)log Y<=eta L. No modelo ALGÉBRICO dos principais com g(r)=2/r-1/r², cada bloco tem soma g(r) limitada e produto (1-g(r)) limitado inferiormente por constante positiva (Mertens). Portanto, mantendo o fatorial como em 121 §4, T_j/V_j <= exp(-k_j log k_j/2) para k0 suficientemente grande; telescopar e somar a série geométrica majorante dá

    E B << V(Y) exp(-k0 log k0/2),
    V(Y)=prod_{r<=Y}(1-1/r)^2 << (log Y)^(-2).

Nenhuma independência é pressuposta para inteiros físicos. No filtro sf use sum_{a²|UV,P^-(a)>Y} mu(a), truncado a<=n^delta antes do crivo. A cauda, em todos d,c e pares U,V juntos, custa n^(1-delta+o(1))+n^(2/3+o(1)) por contagem de representações a²|t, pois todas as multiplicidades por t são limitadas por potências fixas de tau_div(t), e W e log p também são n^o(1). Não se multiplica pelo número de padrões. A identidade local de 106 §3 tem cinco parcelas para r²|UV; o filtro de r|UV tem três. Suas expansões têm l_i<=a² e, onde e é o divisor do crivo graduado, não uma potência real. Como a só usa primos >Y, os suportes de a,e são disjuntos. A densidade sem sinal do filtro quadrático é G(a)=prod_{r|a}(3/r²-2/r³); a soma absoluta correspondente usa 3/r²+2/r³, e ambas somas sobre a convergem. No erro positivo do crivo, preservam-se os sinais internos dos indicadores para avaliar G(a) E B. Não se troca uma majorante de indicador diretamente por igualdade numa soma assinada.

Os restos agregados custam n^(.99+alpha+delta+eta+o(1)): somar (d,c) custa <=sum_{d<=n^alpha}tau_div(d)=n^(alpha+o(1)); expansões de a,e custam n^(delta+eta+o(1)) incluindo coeficientes do majorante B e integração de camadas. É o(H). O principal assinado do polinômio P é o(H) mesmo em norma L1 por padrão, usando sum_{d<=n^alpha}tau_div(d)/d=O(L²), os pesos de expansão absolutos <<log² Y, e economia arbitrária em L. O erro positivo de substituição por P, após integrar s e W, é no máximo

    C exp(-k0 log k0/2) * V(Y)
        sum_{Y^theta<q<=Y} sum_{p<q} (2log p log q)/(pq)
                          prod_{q<r<=Y}(1+2/r) + o(1)

em unidades H. A extensão de produto d no principal positivo é legítima e dá o fator 2 por escolha de c|m. Mertens: prod_{q<r<=Y}(1+2/r) << (log Y/log q)^2, sum_{p<q}log p/p<<log q, sum_{Y^theta<q<=Y}1/q<<1+log(1/theta). Assim a expressão é <<_theta exp(-k0 log k0/2)+o(1). Esta é uma economia por sinais na faixa externa onde o crivo profundo em norma absoluta exigia controlar a série da 158.

## 4. Padrões de produto grande: Rankin relativo, sem perda em log n

A cauda de 156, para Y subexponencial, não se transfere diretamente a Y=n^beta fixo com o momento de Shiu não filtrado. Aqui mantenha a rugosidade do COFATOR. Se d>n^alpha, comece com f=pq<=Y², multiplique primos restantes de d até cruzar n^alpha/Y; beta<alpha/3 garante

    n^alpha/Y<f<=n^alpha, f|d, pq|f.

Escreva f=pq b, t=fv. Como t é sf, 2^omega(t)=2^omega(f)2^omega(v), e P^-(v)>q. Retire sf e Q só no majorante. Por Shiu para g(v)=2^omega(v)1_{P^-(v)>q}, intervalo x=n²/f, comprimento H/f>=x^(1/3), módulo 1, temos

    sum_v g(v) << H/(f L) (L/log q)^2.

As hipóteses g(p^j)<=2^j e g(v)<<_eps v^eps são uniformes em q, logo a constante é absoluta. Pelo majorante de A da seção 2, contando todos os f testemunhas (positividade) e p,q, a cauda/H é limitada por

    C sum_{Y^theta<q<=Y} sum_{p<q} (log p)/(pq) * L/(log q)^2
        * sum_{b sf, primos em (q,Y], pq b>n^alpha/Y} 2^omega(b)/b.

Ponha u=alpha/beta, v0=(1/2)log u, sigma=v0/log Y. Rankin no somatório de b, usando pq<=Y², dá

    sum_b 2^omega(b)/b
        <= exp(-(u-3)v0) prod_{q<r<=Y}(1+2 r^sigma/r)
        <= exp(-(u-3)v0 + C_theta sqrt(u)).

Usa-se sum_{q<r<=Y}1/r<<1+log(1/theta), uniforme em n grande. A soma restante em p,q é <<_theta 1/beta, pela soma de log p/p e log q>=theta beta L. Logo, para beta suficientemente pequeno em função de theta, a cauda é <<_theta exp(-c beta^(-1)log(1/beta)), com c>0 absoluto (alpha é fixo). Aqui a fatoração de 2^omega é física em t sf, não uma suposição de independência, e o cofator retém rugosidade até q. Com §3 conclui-se (1). A ordem dos limites beta fixo, n->infty, beta pequeno é indispensável no enunciado.

## 5. Evidência, fontes e limites

Código exact_outer_pattern_162.js, commit b5c03d8ffc5b5a71f0cb424b8eb1f206f3a18a3e, blob 9678c2f4e33dbf883c2511edb8528e3a0233b683. O corpo run foi executado duas vezes em V8, saídas idênticas:

    {"windows":91,"cases":14971,"odd":9585,"quartets":45343,"patternChecks":7131,"witnesses":62,"tailChecks":62,"bonf":845,"quadratic":80}

91 janelas n=20,23,...,290, cortes Y=7,17,31; fatoração exata de t, pesos aditivos inteiros p no lugar de log p e numerador inteiro de W. 9585 casos ímpares anulados exatamente pelo projetor, 7131 agregações por padrão (com repetições entre janelas/cortes). Testes das testemunhas com cortes artificiais R=Y³,Y⁴, das identidades de crivo e da cota por âncoras. Nenhum teste certifica o regime assintótico, Shiu, o lema recíproco ou a desigualdade (1). Exploração separada de decodificação gananciosa da norma contínua da 158 em Python/NumPy (500000 amostras por k, semente 162, k=1,...,12) apresentou correlações aproximadas 0.526 no k=6 e 0.146 no k=12; cota por exigir todos os bits corretos foi fraca (já negativa no k=5 em outra amostra de um milhão). Não usada na prova, não certifica o limiar da 161; optamos por não aprofundar essa rota.

Fontes primárias verificadas por imagem: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119 (formulação de Shiu e uniformidade de constantes), https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf ; Green–Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), p.1876, lema 4.1, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf . O TNP clássico para mu foi conferido no texto da p.1864. Mertens conforme 150/156 e Rosser–Schoenfeld, DOI 10.1215/ijm/1255631807 (registro e texto consultados; sem nova inspeção visual desta última referência). A aplicação recíproca é interna à 105–107; não atribuímos (1) a esses autores nem reivindicamos novidade científica.

Decisão: conservar a soma assinada até o padrão completo e manter rugosidade física no controle da cauda, em lugar de ampliar a série positiva da 158. Ganho: tolerância exponencial em beta^-1 log(1/beta) para toda a família de padrões exatos externos, sem limite final de produto e uniforme em primorial Q. A faixa q<=Y^theta não é coberta por (1); também não q>Y, semiprimos fora da banda, repetidos, R_Q ou E_Q global. Não há demonstração de Legendre/RH, certificação Lean, limiar efetivo ou revisão independente. Nenhum force, merge, PR upstream, build remoto solicitado ou despesa externa.
