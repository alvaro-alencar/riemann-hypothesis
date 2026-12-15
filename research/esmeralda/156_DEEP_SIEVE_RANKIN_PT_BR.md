# Etapa 156 — Corte maior por Rankin inclinado e crivo profundo restrito

15/12/2026. HEAD inicial 1917de9604b8f0ecd4d7c9457712b50eac840a70 (155); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 149, 150, 153, 154 e 155. Não reivindicamos prioridade. Os dois novos lemas de cauda e crivo são incondicionais. Sua transferência aritmética para J utiliza a discrepância bilateral por componente da 149 e o agrupamento assinado da 152/154, ainda sem auditoria independente.

## 1. Resultado e decisão

L=log n, ell=log L, H=2n+1, z~delta L, a0=1/50, W e A(t) da 150. Seja J(Z) a soma W(t)|A(t)| sobre t squarefree, coprimo ao primorial Q_z, omega(t)>=4 par, no intervalo aberto entre n² e (n+1)², com segundo menor primo q<=Z. Substitua o corte de rugosidade da 154–155, Y_old=exp(L/ell²), por Y=exp(V), V=L/ell, e escolha nível do crivo D=floor(n^.01), NÃO D=floor(Y).

Sob a hipótese de discrepância interna explicitada na seção 4:
    J(exp(L/ell^(1+eps)))/H <<_(delta,eps) ell^(-1/48)+ell^(-eps/12)  (eps>0 fixo).
Em particular TODO q<=Y_old agora tem contribuição o(H), embora a extensão direta ao corte antigo estivesse bloqueada pelo principal relaxado da 155. Não há contradição: alteramos o corte e a maneira de calcular a densidade, não refutamos a cota inferior de 155.

Adicionalmente, para qualquer theta em (0,1) fixo, a contribuição J_outer da classe Y^theta<q<=Y satisfaz
    limsup J_outer/H <= 2 exp(-2 gamma) log(1/theta).
Para theta=1/10 o lado direito é aproximadamente 1.4516 (<2), contra 4.6052 para o principal bruto de duas âncoras com D=Y. Ainda falta a zona entre os dois cortes e q>Y, bem como outros termos de E_Q. Não somar essas cotas como se cobrissem a totalidade.

## 2. Cauda por inclinação de Rankin mais forte

d é o produto de TODOS os primos <=Y de t squarefree. Se d>n^a0, existe divisor testemunha f de d com n^a0/Y<f<=n^a0: multiplique primos até cruzar n^a0/Y. Cada f tem <=2H/f múltiplos na janela. Para sigma=(log ell)/(2V), a contagem relativa é <=
    2 exp(-sigma(a0 L - V)) prod_{p<=Y}(1+p^(-1+sigma)).
O passo essencial é não estimar a soma inclinada por exp(sigma V) sum 1/p. Pela desigualdade e^u-1<=u e^u (u>=0) e Mertens,
    sum_{p<=Y} p^(-1+sigma)
      <= sum_{p<=Y}1/p + sigma exp(sigma V) sum_{p<=Y}log p/p
      = O(ell)+O(sqrt(ell) log ell)=O(ell).
Logo a proporção da cauda é <= exp(-a0 ell log ell/2+O(ell)), menor que qualquer potência negativa de L. O segundo momento de Shiu para tau(t)^2 na janela (x=n², y=H, módulo 1, alpha=1/3, g(p^j)=(j+1)^2<=4^j, g(t)<<_eps t^eps) dá sum tau(t)^2 << H L³. Com W<=15/8 e |A(t)|<<L tau(t), Cauchy–Schwarz torna o peso normalizado da cauda o(L^-C) para todo C fixo. Esta parte não usa crivo bilateral nem RH. O Rankin da 150 com sigma=1/V sozinho daria apenas exp(-a0 ell+O(ell)) no novo corte e não justificaria a passagem.

## 3. Densidade do crivo restrito a primos <=Y com nível D independente

P=prod_{p<=Y}p, I={d<=D:d|P}, G_Y(D)=sum_{d in I}1/phi(d). Para d in I, defina
    w_d=mu(d) d/phi(d) * G_{Y,d}(D/d)/G_Y(D),
    G_{Y,d}(u)=sum_{m<=u,m|P,(m,d)=1}1/phi(m).
w_d=0 fora de I. Temos w_1=1 e |w_d|<=1: (d/phi(d)) G_{Y,d}(D/d) é a soma dos pesos 1/phi(e m) com e|d e m admissível, todos distintos e pertencentes a I. Assim 1_{(U,P)=1} <= (sum_{d|U}w_d)^2.
A identidade (d,e)=sum_{r|(d,e)}phi(r) diagonaliza Q=sum w_d w_e/[d,e] como sum_{r in I}phi(r)(sum_{d in I,r|d}w_d/d)^2. Pela inversão de Möbius a soma interior vale mu(r)/(phi(r)G_Y(D)); segue Q=1/G_Y(D). Para U,V, dois quadrados dão principal 1/G_Y(D)^2 se a discrepância para divisibilidades separadas é uniforme.

O produto TOTAL é T_Y=prod_{p<=Y}(1+1/(p-1))=prod p/(p-1)~exp(gamma)V por Mertens. Normalizando os pesos 1/phi(d) por T_Y, o divisor aleatório de P escolhe independentemente cada p com probabilidade 1/p. E log d=sum log p/p=V+O(1). Markov fornece
    0<=1-G_Y(D)/T_Y <= (V+O(1))/log D=O(1/ell).
Portanto G_Y(D)~exp(gamma)V, e 1/G_Y(D)^2~exp(-2 gamma)/V². O fator exp(-2 gamma)=0.31523675... é uma redução de aproximadamente 68.5% sobre 1/G(floor Y)^2~1/V², para o MESMO corte Y. Não se está crivando por primos maiores que Y; fazer isso seria incorreto para U,V apenas Y-rugosos. O principal de 155 com seu corte original recebe o mesmo fator se usamos D=n^.01 e o crivo restrito aos primos daquele corte. O liminf conhecido 49/24 passa a exp(-2 gamma)*49/24 (aprox. 0.6436) como cota inferior, insuficiente agora para provar que a expressão excede 2; isto NÃO é uma cota superior para o novo principal completo.

## 4. Transferência e controle de erros

Conservar d<=n^a0, m=2+ceil(4 log R), R=min((log q)^(1/4), V/log q). Para q<=exp(L/ell^(1+eps)), R>=2 eventualmente e q^R<=Y. A distribuição auxiliar de Euler das âncoras continua 2/(r+2), e a 154 prova E rho_j << R^-1/12, com j=min(m,omega(d)). A parte nova é que a cauda da seção 2 permite o Y maior; m=O(ell) e os limites da discrepância continuam os mesmos.

Hipótese de trabalho: para d<=n^a0, R_l>=n/d, B_h<=n+1, qualquer banda (R_l,B_h] de U, subintervalo de t de comprimento h<=H e divisores l1,l2<=D², a contagem d U V=t, l1|U, l2|V tem principal h log(B_h/R_l)/(d l1 l2), discrepância O(n^(7/8) log(2n)) antes da soma dos pesos. É exatamente o passo de 149 seção 3, sem validação externa nesta rodada. Expandir os dois quadrados da seção 3 custa <=D^4 termos de módulo <=1. Os superníveis do núcleo agrupado F_j têm O(2^m) componentes e altura O(2^m L), com a banda externa da 154. O peso W é tratado por seus superníveis e sua integral H. Os erros normalizados são O(4^m D^4 n^(2a0+7/8-1) L²) = O(4^m n^(-9/200) L²), mais a fronteira O(4^m L³/n), ambos o(L^-C) para C fixo. Aqui D=n^.01 cabe no orçamento explicitamente; não se omite o custo dos quatro índices do crivo.

O mesmo principal de 154, agora com G_Y(D), é
    2/G_Y(D)^2 sum_{z<p<q<=Z} (log p log q)/(pq) P(q) E_q[rho_j],
    P(q)=prod_{q<r<=Y}(1+2/r).
Por Mertens P(q)~(V/log q)^2 uniformemente q>=z->infty. Sum_{z<p<q}log p/p<<log q. Somando escalas diádicas em log q como na 154 resulta
    J(Z)/H << (log z)^(-1/48)+(log Z/V)^(1/12)+o(L^-C)
            << ell^(-1/48)+ell^(-eps/12).
Não reivindicamos independência dos fatores de inteiros reais: P(q) e E_q são apenas produto de Euler positivo do majorante.

Na zona exterior Y^theta<q<=Y, tome somente duas âncoras (rho<=1, m=2). O principal bruto torna-se, por 150 e soma parcial,
    (2 exp(-2 gamma)+o(1)) integral_{theta V}^V (u-log z)/u² du
    -> 2 exp(-2 gamma) log(1/theta).
A faixa está afastada de u=0, logo o erro de Mertens é uniforme; o termo de fronteira log((n+1)/n) é desprezível. A contribuição exterior é da mesma classe squarefree de paridade par e omega>=4; descarta-se a paridade apenas dentro da majorante. Para k=0 adicional e d<=n^a0, toda banda do núcleo implica U,V>=n/d (para V use t=dUV>n² e U<=n+1, o que dá V>n²/(d(n+1)), comparável a n/d); logo ambos excedem Y para n grande. Exigir dois fatores grandes nessa classe não é uma nova economia: a geometria já os força. A paridade do residual ainda não foi explorada.

## 5. Evidências

deep_sieve_rankin_test.js, commit 7a7645d1d9ff283b410e418b8445cf5f4f6888d6, blob 0581c5b97deceee0927ce135f0d1ae90cf082daa. Corpo run efetivamente executado duas vezes em V8, com saídas idênticas: 37 configurações de crivo restrito, 1263 pesos exatos com |w|<=1, 37 formas quadráticas exatas, 2542 verificações da majorante de indicador, 37 desigualdades de cauda Rankin com expoente 1, 3310 testemunhas de divisor para t squarefree até 150000, T=1000,Y=47. As identidades de crivo usam denominadores inteiros comuns e BigInt. A cauda testada é finita, não a escolha assintótica de sigma. O diagnóstico em ponto flutuante mostra a fração G_Y(D)/T_Y, não J ou E_Q; sua terceira coluna é F*P/G_num² (quantidade auxiliar), não uma densidade bilateral. No conjunto de primos <=19, D=361 a fração é 0.9650485737, e D=P a fração é 1. Os testes não certificam discrepância nem Shiu.

Fontes: Rosser–Schoenfeld (1962), https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf , p.65 eq.(2.9), p.68 eqs.(2.30)–(2.32), conferidas por imagem. Nair–Tenenbaum (1998), Short sums of certain arithmetic functions, p.119, https://projecteuclid.org/journals/acta-mathematica/volume-180/issue-1/Short-sums-of-certain-arithmetic-functions/10.1007/BF02392880.pdf , formulação de Shiu recuperada pelo índice textual; acesso direto ao PDF dos autores falhou nesta rodada, não alegamos inspeção visual dessa fonte. O crivo restrito foi derivado algebricamente acima.

## 6. Limites

Resultado condicionado à discrepância e ao agrupamento internos apenas na transferência aritmética. Não prova cota global E_Q/H<2, nem melhoria em R_Q, nem RH/Legendre. Sem Lean, auditoria independente ou limiar efetivo. Decisão: primeiro recuperar o fator de densidade do crivo e ampliar a região de cancelamento, pois a restrição de cardinalidade residual sozinha não reduz a classe k=0. Próximo alvo: região intermediária com log q/V tendendo a zero lentamente e q>Y, ou cancelamento entre classes; não há estimativa global nesta rodada. Nenhum force, merge, PR upstream, build remoto solicitado ou despesa externa.
